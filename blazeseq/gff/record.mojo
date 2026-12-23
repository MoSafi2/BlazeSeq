"""GFF3 record types.

GFF3 uses 9 tab-delimited columns: seqid, source, type, start, end,
score, strand, phase, attributes. Coordinates are 1-based inclusive.
Attributes format: key=value;key=v1,v2 (URL-encoded, multi-value).
"""

from std.collections import List
from std.collections.string import String, StringSpan
from blazeseq.byte_string import BString
from blazeseq.io.writers import Writer
from blazeseq.features.ranges import _strand, _coordinate
from blazeseq.features import Position, Interval, Region, GenomicRegion, Strand
from blazeseq.gff.attributes import (
    Gff3Attributes,
    _write_encoded,
)
from blazeseq.errors import ParseContext
from blazeseq.io.fields import unsigned, field_error, feature_score
from blazeseq.errors import ParseError
from blazeseq.io.delimited import DelimitedView
from blazeseq.gff.attributes import Gff3AttributeView
from blazeseq.features.attributes import decode


comptime Gff3Strand = Strand
comptime SequenceRegion = Region


@fieldwise_init
struct Gff3View[O: ImmOrigin](Copyable, GenomicRegion, Movable):
    """Borrowed nine-column feature with checked field access."""

    var row: DelimitedView[Self.O, 9]
    var strict: Bool

    def seqid(self) -> StringSpan[origin=Self.O]:
        return StringSpan[origin=Self.O](unsafe_from_utf8=self.row.get_span(0))

    def source(self) -> StringSpan[origin=Self.O]:
        return StringSpan[origin=Self.O](unsafe_from_utf8=self.row.get_span(1))

    def feature_type(self) -> StringSpan[origin=Self.O]:
        return StringSpan[origin=Self.O](unsafe_from_utf8=self.row.get_span(2))

    def attributes_span(self) -> Span[Byte, Self.O]:
        return self.row.get_span(8)

    def attributes(self) -> Gff3AttributeView[Self.O]:
        return {self.attributes_span(), self.row.ctx}

    def start(self) raises ParseError -> UInt64:
        return _coordinate(self.row.get_span(3), self.row.ctx)

    def end(self) raises ParseError -> UInt64:
        return _coordinate(self.row.get_span(4), self.row.ctx)

    def score(self) raises ParseError -> Optional[Float64]:
        return feature_score(self.row.get_span(5), self.row.ctx)

    def strand(self) raises ParseError -> Optional[Gff3Strand]:
        return _strand[True](self.row.get_span(6), self.row.ctx)

    def phase(self) raises ParseError -> Optional[Byte]:
        var data = self.row.get_span(7)
        if len(data) == 1:
            if data[0] == 46:
                if self.feature_type() == "CDS":
                    raise field_error(self.row.ctx, "CDS requires phase")
                return None
            if 48 <= data[0] <= 50:
                return data[0] - 48
        raise field_error(self.row.ctx, "Invalid phase")

    def start_position(self) raises ParseError -> Position:
        return Position(self.start(), True)

    def end_position(self) raises ParseError -> Position:
        return Position(self.end(), True)

    def interval(self) raises ParseError -> Interval:
        var lo = self.start()
        var hi = self.end()
        if lo > hi:
            raise field_error(self.row.ctx, "Start exceeds end")
        return Interval(lo - 1, hi, True)

    def to_region(self) raises ParseError -> Region:
        return Region(
            decode[False](self.row.get_span(0), self.row.ctx), self.interval()
        )

    def intersects(self, target: Region) raises -> Bool:
        if "%" in self.seqid():
            return self.to_region().intersects(target)
        return (
            self.seqid() == target.name.as_string_slice()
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
struct Gff3Record(Copyable, GenomicRegion, Movable, Writable):
    """Single GFF3 feature (owned). Coordinates 1-based inclusive."""

    var region: Region
    var Source: BString
    var Type: BString
    var Score: Optional[Float64]
    var Strand: Optional[Gff3Strand]
    var Phase: Optional[UInt8]
    var Attributes: Gff3Attributes

    def __init__(out self):
        self = Self(
            Region(BString(), Interval(0, 0, True)),
            BString(),
            BString(),
            None,
            None,
            None,
            Gff3Attributes(),
        )

    @inline(.always)
    def seqid(ref self) -> String:
        return self.region.name.to_string()

    @inline(.always)
    def source(ref self) -> String:
        return self.Source.to_string()

    @inline(.always)
    def feature_type(ref self) -> String:
        return self.Type.to_string()

    def interval(self) -> Interval:
        return self.region.bounds

    def intersects(self, target: Region) -> Bool:
        return self.region.intersects(target)

    def start(self) -> UInt64:
        return 0 if self.interval().is_empty() else self.interval().start() + 1

    def end(self) -> UInt64:
        return self.interval().end()

    def start_position(self) raises -> Position:
        return Position(self.start())

    def end_position(self) raises -> Position:
        return Position(self.end())

    def get_attribute(ref self, key: String) -> Optional[BString]:
        return self.Attributes.get(key)

    def get_all_attributes(ref self, key: String) -> List[BString]:
        """Return all values for key (for multi-value GFF3 attributes like Parent).
        """
        return self.Attributes.get_all(key)

    def write_to[w: Writer](self, mut writer: w):
        """Write one tab-delimited GFF3 line."""
        _write_encoded(self.region.name, writer)
        writer.write("\t")
        writer.write(self.Source.to_string())
        writer.write("\t")
        writer.write(self.Type.to_string())
        writer.write("\t")
        writer.write(self.start())
        writer.write("\t")
        writer.write(self.end())
        writer.write("\t")
        if self.Score:
            writer.write(String(self.Score.value()))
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
    var strand: Optional[Gff3Strand]


def _parse_uint64_span(span: Span[UInt8, _]) raises -> UInt64:
    """Parse a span of ASCII decimal digits as UInt64. Raises on empty or invalid.
    """
    return unsigned(span, ParseContext(0, 0, 0))


def parse_target_attribute(value: BString) raises -> TargetAttribute:
    """Parse a GFF3 Target attribute value: 'target_id start end [strand]'.

    Coordinates are 1-based. Strand (+ or -) is optional.
    Single-pass over the span; never builds an intermediate token list.
    """
    var span = value.as_span()
    var n = len(span)
    var i: Int = 0

    # Skip leading spaces
    while i < n and span[i] == UInt8(ord(" ")):
        i += 1

    # Token 1: target_id
    var id_start = i
    while i < n and span[i] != UInt8(ord(" ")):
        i += 1
    if i == id_start:
        raise Error(
            "GFF3 Target: expected 'target_id start end [strand]', got fewer"
            " fields"
        )
    var target_id = BString(span[id_start:i])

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

    return TargetAttribute(
        Region(target_id^, Interval(Position(start), Position(end))), strand
    )
