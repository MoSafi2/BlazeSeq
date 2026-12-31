"""GFF3 record types.

GFF3 uses 9 tab-delimited columns: seqid, source, type, start, end,
score, strand, phase, attributes. Coordinates are 1-based inclusive.
Attributes format: key=value;key=v1,v2 (URL-encoded, multi-value).
"""

from std.collections import List
from std.collections.string import String, StringSpan
from blazeseq.byte_string import BString
from blazeseq.io.writers import Writer
from blazeseq.utils import memchr
from blazeseq.features.ranges import _strand, _coordinate, _closed_interval
from blazeseq.features import Position, Interval, Region, Strand
from blazeseq.gff.attributes import (
    Gff3Attributes,
    _write_encoded,
    _target_id_end,
)
from blazeseq.errors import ParseContext
from blazeseq.io.fields import unsigned, field_error, feature_score
from blazeseq.errors import ParseError
from blazeseq.io.delimited import DelimitedView
from blazeseq.gff.attributes import Gff3AttributeView
from blazeseq.features.attributes import decode


comptime Gff3Strand = Strand
"""Alias for `Strand` including the GFF3 unknown orientation."""
comptime SequenceRegion = Region
"""Alias for `Region` representing a GFF3 sequence-region directive."""


@fieldwise_init
struct Gff3View[O: ImmOrigin](Copyable, Movable):
    """Borrow a nine-column row until the next read. Typed access can raise after
    row framing succeeds. Use `validate()` to check the whole feature.
    """

    var row: DelimitedView[Self.O, 9]
    """Borrowed tab-separated fields and their source location."""
    var strict: Bool
    """Whether to enforce the format’s stricter validation rules."""

    def seqid(self) raises ParseError -> String:
        """Return the decoded sequence identifier for comparison with region
        directives. Escaped input can differ from the raw column.
        """
        var raw = self.row.get_span(0)
        if memchr(haystack=raw, chr=37) < 0:
            return String(self.raw_seqid())
        return decode[False](raw, self.row.ctx).to_string()

    def raw_seqid(self) -> StringSpan[origin=Self.O]:
        """Borrow the sequence identifier before percent decoding."""
        return StringSpan[origin=Self.O](unsafe_from_utf8=self.row.get_span(0))

    def source(self) -> StringSpan[origin=Self.O]:
        """Program or data source that produced the annotation."""
        return StringSpan[origin=Self.O](unsafe_from_utf8=self.row.get_span(1))

    def feature_type(self) -> StringSpan[origin=Self.O]:
        """Feature classification such as gene or exon."""
        return StringSpan[origin=Self.O](unsafe_from_utf8=self.row.get_span(2))

    def attributes_span(self) -> Span[Byte, Self.O]:
        """Borrow the unparsed ninth column."""
        return self.row.get_span(8)

    def attributes(self) -> Gff3AttributeView[Self.O]:
        """Borrow the ninth column for lazy lookup. Use to_owned() on the
        result for repeated lookups after advancing.
        """
        return {self.attributes_span(), self.row.ctx}

    def start(self) raises ParseError -> UInt64:
        """Return the one-based inclusive start. Use interval() for zero-
        based offsets.
        """
        return _coordinate(self.row.get_span(3), self.row.ctx)

    def end(self) raises ParseError -> UInt64:
        """Return the one-based inclusive end."""
        return _coordinate(self.row.get_span(4), self.row.ctx)

    def score(self) raises ParseError -> Optional[Float64]:
        """Parse a numeric score. A dot returns None and a malformed numeric token
        raises ParseError.
        """
        return feature_score(self.row.get_span(5), self.row.ctx)

    def strand(self) raises ParseError -> Optional[Gff3Strand]:
        """Return the strand when specified."""
        return _strand[True](self.row.get_span(6), self.row.ctx)

    def phase(self) raises ParseError -> Optional[Byte]:
        """Return 0, 1 or 2 bases of coding offset. A dot means absent except on a
        CDS, where missing phase raises.
        """
        var data = self.row.get_span(7)
        if len(data) == 1:
            if data[0] == 46:
                if (
                    self.feature_type() == "CDS"
                    or self.feature_type() == "SO:0000316"
                ):
                    raise field_error(self.row.ctx, "CDS requires phase")
                return None
            if 48 <= data[0] <= 50:
                return data[0] - 48
        raise field_error(self.row.ctx, "Invalid phase")

    def interval(self) raises ParseError -> Interval:
        """Convert one-based inclusive coordinates to half-open bounds. A feature
        spanning bases 1 through 3 becomes [0, 3).
        """
        return _closed_interval(self.start(), self.end(), self.row.ctx)

    def to_region(self) raises ParseError -> Region:
        """Combine the reference name and half-open bounds into an owned
        region.
        """
        return Region(
            decode[False](self.row.get_span(0), self.row.ctx), self.interval()
        )

    def intersects(self, target: Region) raises -> Bool:
        """Test for at least one shared base on the same reference."""
        if "%" in self.raw_seqid():
            return self.to_region().intersects(target)
        return (
            self.raw_seqid() == target.name.as_string_slice()
            and self.interval().intersects(target.bounds)
        )

    def _required(self) raises ParseError:
        if self.strict and (
            not len(self.row.get_span(0))
            or not len(self.row.get_span(1))
            or not len(self.row.get_span(2))
            or not len(self.row.get_span(8))
        ):
            raise field_error(self.row.ctx, "Missing required feature field")

    def _checked_attributes(self) raises ParseError -> Gff3Attributes:
        self._required()
        var attrs = self.attributes()._materialize()

        return attrs^

    def validate(self) raises ParseError:
        """Check the row and raise ParseError with source context for invalid
        data.
        """
        _ = self.interval()
        _ = self.score()
        _ = self.strand()
        _ = self.phase()
        self._required()
        var cursor = self.attributes().items()
        while cursor.next_item():
            pass
        _ = decode[False](self.row.get_span(0), self.row.ctx)

    def replace(self, mut record: Gff3Record) raises ParseError:
        """Parse the borrowed row into an existing owner. Reuse its storage when
        the previous record is no longer needed.
        """
        var bounds = self.interval()
        var score = self.score()
        var strand = self.strand()
        var phase = self.phase()
        var attrs = self._checked_attributes()
        record.region.name = decode[False](self.row.get_span(0), self.row.ctx)
        record.Source.clear()
        record.Source.extend(self.row.get_span(1))
        record.Type.clear()
        record.Type.extend(self.row.get_span(2))
        record.region.bounds = bounds
        record.Score = score
        record.Strand = strand
        record.Phase = phase
        record.Attributes = attrs^

    def to_record(self) raises ParseError -> Gff3Record:
        """Parse and copy the row before advancing. Malformed fields can still
        raise during conversion. Use `replace()` to reuse an existing owner.
        """
        var bounds = self.interval()
        return Gff3Record(
            Region(decode[False](self.row.get_span(0), self.row.ctx), bounds),
            BString(self.row.get_span(1)),
            BString(self.row.get_span(2)),
            self.score(),
            self.strand(),
            self.phase(),
            self._checked_attributes(),
        )


@fieldwise_init
struct Gff3Record(Copyable, Movable, Writable):
    """Own a decoded GFF3 feature independently of the reader. Stored start and
    end positions are one-based and inclusive.
    """

    var region: Region
    """Reference name and zero-based, half-open bounds."""
    var Source: BString
    """Program or data source that produced the annotation."""
    var Type: BString
    """Feature classification such as gene or exon."""
    var Score: Optional[Float64]
    """Optional numeric feature score."""
    var Strand: Optional[Gff3Strand]
    """Strand annotation for this feature."""
    var Phase: Optional[UInt8]
    """Coding offset in bases, when supplied."""
    var Attributes: Gff3Attributes
    """Parsed attributes owned by this feature."""

    def __init__(out self):
        """Create an empty destination for read_into() or a view’s replace()
        method.
        """
        self = Self(
            Region(BString(), Interval(0, _validated_end=0)),
            BString(),
            BString(),
            None,
            None,
            None,
            Gff3Attributes(),
        )

    @inline(.always)
    def seqid(ref self) -> String:
        """Return the reference sequence identifier."""
        return self.region.name.to_string()

    @inline(.always)
    def source(ref self) -> String:
        """Program or data source that produced the annotation."""
        return self.Source.to_string()

    @inline(.always)
    def feature_type(ref self) -> String:
        """Feature classification such as gene or exon."""
        return self.Type.to_string()

    def interval(self) -> Interval:
        """Return zero-based bounds with an exclusive end."""
        return self.region.bounds

    def start(self) -> UInt64:
        """Return the one-based inclusive start. Use interval() for zero-
        based offsets.
        """
        return 0 if self.interval().is_empty() else self.interval().start() + 1

    def end(self) -> UInt64:
        """Return the one-based inclusive end."""
        return self.interval().end()

    def get_attribute(ref self, key: String) -> Optional[BString]:
        """Look up an attribute by name and return its first value if
        present.
        """
        return self.Attributes.get(key)

    def get_all_attributes(ref self, key: String) -> List[BString]:
        """Return all values for key (for multi-value GFF3 attributes like Parent).
        """
        return self.Attributes.get_all(key)

    def write_to[w: Writer](self, mut writer: w):
        """Write one tab-delimited GFF3 line."""
        _write_encoded(self.region.name, writer, seqid=True)
        writer.write(t"\t{self.Source}\t{self.Type}\t")
        writer.write(t"{self.start()}\t{self.end()}\t")
        if self.Score:
            writer.write(self.Score.value())
        else:
            writer.write(".")
        writer.write("\t")
        if self.Strand:
            self.Strand.value().write_to(writer)
        else:
            writer.write(".")
        writer.write("\t")
        if self.Phase:
            writer.write(self.Phase.value())
        else:
            writer.write(".")
        writer.write("\t")
        self.Attributes.write_to(writer)
        writer.write("\n")


# ---------------------------------------------------------------------------
# TargetAttribute — structured form of the GFF3 Target attribute value
# ---------------------------------------------------------------------------


@fieldwise_init
struct TargetAttribute(Copyable, Movable):
    """Decoded GFF3 Target extent and optional orientation."""

    var region: Region
    """Target reference and aligned interval."""
    var strand: Optional[Gff3Strand]
    """Orientation of the alignment on the target, if present."""


def _parse_uint64_span(span: Span[UInt8, _]) raises -> UInt64:
    """Parse a span of ASCII decimal digits as UInt64. Raises on empty or invalid.
    """
    return unsigned(span, ParseContext(0, 0, 0))


def parse_target_attribute(value: BString) raises -> TargetAttribute:
    """Parse the decoded Target value without the attribute key. Spaces within the
    target identifier are allowed.
    """
    var span = value.as_span()
    var n = len(span)
    var i = _target_id_end(span)
    if not i:
        raise Error("GFF3 Target: expected target_id start end [strand]")
    var target_id = BString(span[:i])

    # Skip space(s)
    while i < n and span[i] == UInt8(ord(" ")):
        i += 1

    # Token 2: start
    var start_begin = i
    while i < n and span[i] != UInt8(ord(" ")):
        i += 1
    if i == start_begin:
        raise Error(
            "GFF3 Target: expected 'target_id start end [strand]', got fewer"
            " fields"
        )
    var start = _parse_uint64_span(span[start_begin:i])

    # Skip space(s)
    while i < n and span[i] == UInt8(ord(" ")):
        i += 1

    # Token 3: end
    var end_begin = i
    while i < n and span[i] != UInt8(ord(" ")):
        i += 1
    if i == end_begin:
        raise Error(
            "GFF3 Target: expected 'target_id start end [strand]', got fewer"
            " fields"
        )
    var end = _parse_uint64_span(span[end_begin:i])

    # Token 4 (optional): strand
    var strand: Optional[Gff3Strand] = None
    while i < n and span[i] == UInt8(ord(" ")):
        i += 1
    if i < n:
        var s = span[i]
        if s == UInt8(ord("+")):
            strand = Optional(Gff3Strand.Plus)
        elif s == UInt8(ord("-")):
            strand = Optional(Gff3Strand.Minus)
        else:
            raise Error("GFF3 Target: strand must be + or -")

        i += 1
        while i < n and span[i] == 32:
            i += 1
        if i != n:
            raise Error("GFF3 Target: trailing text after strand")

    if not start or not end:
        raise Error("GFF3 Target: coordinates must be >= 1")
    if start > end:
        raise Error("GFF3 Target: start must be <= end")
    return TargetAttribute(
        Region(target_id^, Interval(Position(start), Position(end))), strand
    )
