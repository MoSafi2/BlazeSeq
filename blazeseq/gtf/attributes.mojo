"""GTF2.2 attribute parsing.

GTF attributes format: tag "value"; tag "value"; ...
gene_id and transcript_id are mandatory in GTF2.2 (empty for inter/inter_CNS).
All other attributes are optional single-value pairs. Quoted values support
backslash escapes (\" \\ \n \t \r). Unquoted values are also accepted.
"""

from std.collections import List
from std.collections.string import String, StringSpan
from blazeseq.byte_string import BString
from blazeseq.io.writers import Writer


# ---------------------------------------------------------------------------
# GtfAttributes — gene_id + transcript_id as first-class fields
# ---------------------------------------------------------------------------


struct GtfAttributes(Copyable, Movable, Sized, Writable):
    """Parsed GTF column 9 attributes.

    gene_id and transcript_id are mandatory GTF2.2 fields stored directly.
    All other attributes are in _extras as single-value key-value pairs.
    Duplicate keys in _extras are preserved; use get_all() to retrieve all.
    """

    var gene_id: BString
    """Gene identifier from the attributes column."""
    var transcript_id: BString
    """Transcript identifier from the attributes column."""
    var _has_gene: Bool
    var _has_transcript: Bool
    var _extras: List[Tuple[BString, BString]]

    def __init__(out self, var gene_id: BString, var transcript_id: BString):
        """Take ownership of the gene and transcript identifiers."""
        self.gene_id = gene_id^
        self.transcript_id = transcript_id^
        self._has_gene = len(self.gene_id) > 0
        self._has_transcript = len(self.transcript_id) > 0
        self._extras = List[Tuple[BString, BString]]()

    def __init__(out self, *, copy: Self):
        """Copy the identifiers and additional attributes into independent
        storage.
        """
        self.gene_id = copy.gene_id.copy()
        self.transcript_id = copy.transcript_id.copy()
        self._has_gene = copy._has_gene
        self._has_transcript = copy._has_transcript
        var extras = List[Tuple[BString, BString]]()
        for i in range(len(copy._extras)):
            extras.append(
                (copy._extras[i][0].copy(), copy._extras[i][1].copy())
            )
        self._extras = extras^

    def get(ref self, key: String) -> Optional[BString]:
        """Return the first value for the given attribute key, if any."""
        if key == "gene_id" and self._has_gene:
            return Optional(self.gene_id.copy())
        if key == "transcript_id" and self._has_transcript:
            return Optional(self.transcript_id.copy())
        for i in range(len(self._extras)):
            if self._extras[i][0].as_string_slice() == key:
                return Optional(self._extras[i][1].copy())
        return None

    def get_all(ref self, key: String) -> List[BString]:
        """Return all values for key in encounter order (supports duplicate keys).
        """
        var out = List[BString]()
        if key == "gene_id" and self._has_gene:
            out.append(self.gene_id.copy())
        if key == "transcript_id" and self._has_transcript:
            out.append(self.transcript_id.copy())
        for i in range(len(self._extras)):
            if self._extras[i][0].as_string_slice() == key:
                out.append(self._extras[i][1].copy())
        return out^

    def __len__(self) -> Int:
        """Return count of non-empty attributes (gene_id, transcript_id, and extras).
        """
        var count = len(self._extras)
        if self._has_gene:
            count += 1
        if self._has_transcript:
            count += 1
        return count

    def write_to[w: Writer](self, mut writer: w):
        """Emit attributes in GTF format: gene_id "..."; transcript_id "..."; ...
        """
        if not len(self):
            writer.write(".")
            return
        if self._has_gene:
            writer.write('gene_id "')
            _write_gtf_escaped(self.gene_id, writer)
            writer.write('"')
        if self._has_transcript:
            if self._has_gene:
                writer.write("; ")
            writer.write('transcript_id "')
            _write_gtf_escaped(self.transcript_id, writer)
            writer.write('"')
        for i in range(len(self._extras)):
            if i or self._has_gene or self._has_transcript:
                writer.write("; ")
            writer.write(self._extras[i][0].to_string())
            writer.write(' "')
            _write_gtf_escaped(self._extras[i][1], writer)
            writer.write('"')
        writer.write(";")


# ---------------------------------------------------------------------------
def _write_gtf_escaped[w: Writer](value: BString, mut writer: w):
    """Write a GTF attribute value with backslash escaping applied.

    Buffers unescaped runs and emits them as single StringSpan writes,
    so the only per-character overhead is for bytes that need escaping.
    """
    var span = value.as_span()
    var n = len(span)
    var run_start = 0
    for i in range(n):
        var b = span[i]
        var needs_escape = (
            b == UInt8(34)  # "
            or b == UInt8(92)  # \
            or b == UInt8(10)  # newline
            or b == UInt8(9)  # tab
            or b == UInt8(13)  # CR
        )
        if needs_escape:
            if i > run_start:
                writer.write(StringSpan(unsafe_from_utf8=span[run_start:i]))
            if b == UInt8(34):
                writer.write('\\"')
            elif b == UInt8(92):
                writer.write("\\\\")
            elif b == UInt8(10):
                writer.write("\\n")
            elif b == UInt8(9):
                writer.write("\\t")
            else:
                writer.write("\\r")
            run_start = i + 1
    if run_start < n:
        writer.write(StringSpan(unsafe_from_utf8=span[run_start:n]))


from blazeseq.features.attributes import (
    AttributeIndex,
    AttributeItems,
    AttributeValues,
    decode,
)
from blazeseq.errors import ParseContext, ParseError
from blazeseq.io.fields import field_error


@fieldwise_init
struct GtfAttributeView[O: ImmOrigin](Copyable, Movable):
    """Scan only through the first matching attribute. Use `get_all()` for
    repeated keys or parse the entire column to check later fields.
    """

    var raw: Span[Byte, Self.O]
    """Borrowed bytes of the attributes column."""
    var ctx: ParseContext
    """Location used to report malformed attributes."""

    def items(self) -> AttributeItems[Self.O, True]:
        """Scan key and value pairs in source order."""
        return {self.raw, self.ctx, 0}

    def get_all(self, var key: String) -> AttributeValues[Self.O, True]:
        """Traverse matching values lazily in input order. Call `next_value()`
        until None to propagate errors after earlier matches.
        """
        return {self.items(), key^, self.raw[:0], 1}

    def get(self, var key: String) raises ParseError -> Optional[BString]:
        """Decode the first matching value, or return None for an absent key."""
        var values = self.get_all(key^)
        return values.next_value()

    def to_owned(self) raises ParseError -> AttributeIndex:
        """Decode the attributes once and keep them independently of the row.

        Use `get()` on the view for a single lookup. Build this index when
        you need multiple keys or want to keep only the attributes.

        Returns:
            An owned index grouping repeated keys in input order. Its
            `get_all()` returns an empty list for an absent key.

        Raises:
            ParseError: Any attribute in the column is malformed, even if a
                previous lookup found the requested key.

        ```mojo
        from blazeseq import GtfReader

        var reader = GtfReader("genes.gtf")
        if case .some(row) = reader.next_view():
            var attrs = row.attributes().to_owned()
            print(len(attrs.get_all("tag")))
            if case .some(gene) = attrs.get("gene_id"):
                print(gene)
        ```
        """
        return AttributeIndex(self.items())

    def _materialize(self) raises ParseError -> GtfAttributes:
        var cursor = self.items()

        var result = GtfAttributes(BString(), BString())
        while True:
            var item = cursor.next_item()
            if not item:
                return result^
            var (key, value) = item.take()
            if key.as_string_slice() == "gene_id" and not result._has_gene:
                result._has_gene = True
                result.gene_id = value^
            elif (
                key.as_string_slice() == "transcript_id"
                and not result._has_transcript
            ):
                result._has_transcript = True
                result.transcript_id = value^
            else:
                result._extras.append((key^, value^))


def parse_gtf_attributes(span: Span[Byte, _]) raises -> GtfAttributes:
    """Parse the entire GTF attribute column into owned values. Use the attribute
    view for a single lazy lookup.
    """
    return GtfAttributeView(span, ParseContext(0, 0, 0))._materialize()
