"""GFF3 attribute parsing and percent-encoding."""

from std.collections import List
from std.collections.string import String, StringSpan
from blazeseq.byte_string import BString
from blazeseq.io.writers import Writer


# ---------------------------------------------------------------------------
# Gff3Attributes — key -> list of values (supports GFF3 multi-value)
# ---------------------------------------------------------------------------


struct Gff3Attributes(Copyable, Movable, Sized, Writable):
    """Parsed GFF3 attributes: list of (key, list of values).

    Provides typed accessors for GFF3 reserved attributes (ID, Name, Parent,
    Alias, Note, Derives_from, Dbxref, Ontology_term, Is_circular) in addition
    to generic get() / get_all() access.
    """

    var _pairs: List[Tuple[BString, List[BString]]]

    def __init__(out self):
        """Start an empty collection of GFF3 attributes."""
        self._pairs = List[Tuple[BString, List[BString]]]()

    @inline(.always)
    def add(mut self, var key: BString, var value: BString):
        """Append a key-value pair."""
        var t: Tuple[BString, List[BString]] = (key^, [value^])
        self._pairs.append(t^)

    @inline(.always)
    def add_multi(mut self, var key: BString, var values: List[BString]):
        """Append a key with multiple values (GFF3 comma-separated)."""
        self._pairs.append((key^, values^))

    def get(ref self, key: String) -> Optional[BString]:
        """Return first value for key, if any."""
        for i in range(len(self._pairs)):
            if self._pairs[i][0].as_string_slice() == key:
                if len(self._pairs[i][1]) > 0:
                    return Optional(self._pairs[i][1][0].copy())
                return None
        return None

    def get_all(ref self, key: String) -> List[BString]:
        """Return all values for key (GFF3 multi-value attributes)."""
        var out = List[BString]()
        for i in range(len(self._pairs)):
            if self._pairs[i][0].as_string_slice() == key:
                for j in range(len(self._pairs[i][1])):
                    out.append(self._pairs[i][1][j].copy())
        return out^

    def __len__(self) -> Int:
        """Count stored attribute entries, without expanding multi-value
        lists.
        """
        return len(self._pairs)

    # GFF3 reserved attribute typed accessors

    def id(ref self) -> Optional[BString]:
        """ID attribute — unique feature identifier."""
        return self.get("ID")

    def name(ref self) -> Optional[BString]:
        """Name attribute — display name of the feature."""
        return self.get("Name")

    def parent(ref self) -> List[BString]:
        """Parent attribute — part-of relationships (multi-value)."""
        return self.get_all("Parent")

    def aliases(ref self) -> List[BString]:
        """Alias attribute — secondary names (multi-value)."""
        return self.get_all("Alias")

    def note(ref self) -> Optional[BString]:
        """Note attribute — free-text description."""
        return self.get("Note")

    def derives_from(ref self) -> Optional[BString]:
        """Derives_from attribute — processed from relationship."""
        return self.get("Derives_from")

    def dbxref(ref self) -> List[BString]:
        """Dbxref attribute — database cross-references (multi-value)."""
        return self.get_all("Dbxref")

    def ontology_term(ref self) -> List[BString]:
        """Ontology_term attribute — controlled vocabulary terms (multi-value).
        """
        return self.get_all("Ontology_term")

    def is_circular(ref self) -> Bool:
        """Is_circular attribute — True if the feature is circular."""
        var v = self.get("Is_circular")
        if v:
            return v.value().to_string() == "true"
        return False

    def write_to[w: Writer](self, mut writer: w):
        """Emit attributes in GFF3 format: key=value;key=val1,val2."""
        if not len(self._pairs):
            writer.write(".")
        for i in range(len(self._pairs)):
            if i > 0:
                writer.write(";")
            _write_encoded(self._pairs[i][0], writer)
            writer.write("=")
            var target = self._pairs[i][0].as_string_slice() == "Target"
            for j in range(len(self._pairs[i][1])):
                if j > 0:
                    writer.write(",")
                _write_encoded(self._pairs[i][1][j], writer, target=target)


# ---------------------------------------------------------------------------
def _target_id_end(raw: Span[Byte, _]) -> Int:
    """Locate the coordinate suffix of a decoded Target, whose ID may contain spaces.
    """
    var i = len(raw)
    while i and raw[i - 1] == 32:
        i -= 1
    if i >= 2 and raw[i - 2] == 32 and (raw[i - 1] == 43 or raw[i - 1] == 45):
        i -= 2
    for _ in range(2):
        while i and raw[i - 1] == 32:
            i -= 1
        while i and raw[i - 1] != 32:
            i -= 1
    return i - 1 if i else 0


def _write_encoded[
    w: Writer
](value: BString, mut writer: w, *, target: Bool = False, seqid: Bool = False):
    """Protect field and value delimiters when writing decoded bytes."""
    var raw = value.as_span()
    var start = 0
    var digits = "0123456789ABCDEF"
    var id_end = _target_id_end(raw) if target else len(raw)
    for i in range(len(raw)):
        var b = raw[i]
        if (
            b < 32
            or (b == 32 and i < id_end)
            or (seqid and (b == 35 or b == 62))
            or b == 37
            or b == 38
            or b == 44
            or b == 59
            or b == 61
            or b == 127
        ):
            writer.write(StringSpan(unsafe_from_utf8=raw[start:i]))
            var code = Array[Byte, 3](fill=37)
            code[1] = digits.as_bytes()[Int(b) // 16]
            code[2] = digits.as_bytes()[Int(b) % 16]
            writer.write(StringSpan(unsafe_from_utf8=Span(code)))
            start = i + 1
    writer.write(StringSpan(unsafe_from_utf8=raw[start:]))


# RFC 3986 percent-decode (GFF3)
# ---------------------------------------------------------------------------


def _hex_digit(b: UInt8) -> Int:
    """Return 0-15 for hex digit, -1 otherwise."""
    if b >= 48 and b <= 57:  # '0'-'9'
        return Int(b - 48)
    if b >= 65 and b <= 70:  # 'A'-'F'
        return Int(b - 65 + 10)
    if b >= 97 and b <= 102:  # 'a'-'f'
        return Int(b - 97 + 10)
    return -1


def percent_decode(span: Span[UInt8, _]) -> String:
    """Decode RFC 3986 percent-encoding. Used for GFF3 attributes and seqid."""
    var bytes = List[UInt8]()
    var i: Int = 0
    var n = len(span)
    while i < n:
        if span[i] == UInt8(ord("%")) and i + 2 < n:
            var hi = _hex_digit(span[i + 1])
            var lo = _hex_digit(span[i + 2])
            if hi >= 0 and lo >= 0:
                bytes.append(UInt8(hi * 16 + lo))
                i += 3
                continue
        bytes.append(span[i])
        i += 1
    return String(StringSpan(unsafe_from_utf8=Span(bytes)))


def percent_decode_to_bstring(span: Span[UInt8, _]) -> BString:
    """Decode RFC 3986 percent-encoding into BString."""
    var bytes = List[UInt8]()
    var i: Int = 0
    var n = len(span)
    while i < n:
        if span[i] == UInt8(ord("%")) and i + 2 < n:
            var hi = _hex_digit(span[i + 1])
            var lo = _hex_digit(span[i + 2])
            if hi >= 0 and lo >= 0:
                bytes.append(UInt8(hi * 16 + lo))
                i += 3
                continue
        bytes.append(span[i])
        i += 1
    return BString(Span(bytes))


# ---------------------------------------------------------------------------
# GFF3 attributes: key=value; key=val1,val2; ...
# ---------------------------------------------------------------------------


from blazeseq.features.attributes import (
    AttributeIndex,
    AttributeItems,
    AttributeValues,
    decode,
)
from blazeseq.errors import ParseContext, ParseError
from blazeseq.io.fields import field_error


@fieldwise_init
struct Gff3AttributeView[O: ImmOrigin](Copyable, Movable):
    """Scan only through the first match for a single lookup. A malformed later
    attribute can still fail full parsing.
    """

    var raw: Span[Byte, Self.O]
    """Borrowed bytes of the attributes column."""
    var ctx: ParseContext
    """Location used to report malformed attributes."""

    def items(self) -> AttributeItems[Self.O, False]:
        """Scan key and value pairs in source order."""
        return {self.raw, self.ctx, 0}

    def get_all(self, var key: String) -> AttributeValues[Self.O, False]:
        """Scan every value for a key without building an attribute index.

        For `Parent=a,b`, this yields two values. An escaped comma inside a
        value stays part of that value. Use `get()` for the first match or
        `to_owned()` for repeated lookups after the reader advances.

        Args:
            key: Attribute name to match after decoding.

        Returns:
            A cursor borrowing the column. Its `next_value()` returns an owned
            value, None when exhausted, or raises ParseError on malformed input.

        ```mojo
        from blazeseq import Gff3Reader

        var reader = Gff3Reader("features.gff3")
        while case .some(row) = reader.next_view():
            var parents = row.attributes().get_all("Parent")
            while case .some(parent) = parents.next_value():
                print(parent)
        ```
        """
        return {self.items(), key^, self.raw[:0], 1}

    def get(self, var key: String) raises ParseError -> Optional[BString]:
        """Decode the first matching value, or return None for an absent key."""
        var values = self.get_all(key^)
        return values.next_value()

    def to_owned(self) raises ParseError -> AttributeIndex:
        """Parse the column into an independent index for repeated lookups."""
        return AttributeIndex(self.items())

    def _materialize(self) raises ParseError -> Gff3Attributes:
        var cursor = self.items()

        var result = Gff3Attributes()
        while True:
            var item = cursor._next_raw()
            if not item:
                return result^
            var pair = item.take()
            var raw = pair[1]
            var values = List[BString]()
            var start = 0
            for i in range(len(raw) + 1):
                if i == len(raw) or raw[i] == 44:
                    values.append(decode[False](raw[start:i], self.ctx))
                    start = i + 1
            result.add_multi(decode[False](pair[0], self.ctx), values^)


def parse_gff3_attributes(span: Span[Byte, _]) raises -> Gff3Attributes:
    """Decode the entire GFF3 attributes column into owned values. Use the row’s
    attribute view for a single lazy lookup.
    """
    return Gff3AttributeView(span, ParseContext(0, 0, 0))._materialize()
