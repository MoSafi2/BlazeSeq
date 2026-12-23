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
from blazeseq.features import Position, Interval
from blazeseq.gff.attributes import (
    Gff3Attributes,
    _write_encoded,
    _target_id_end,
)


# ---------------------------------------------------------------------------
# Gff3Strand — +, -, ., or ? (GFF3)
# ---------------------------------------------------------------------------


struct Gff3Strand(Copyable, Equatable, TrivialRegisterPassable, Writable):
    """Strand of a GFF3 feature: Plus (+), Minus (-), Unstranded (.), or Unknown (?).
    """

    var value: Int8

    @inline(.always)
    def __init__(out self, value: Int8):
        self.value = value

    comptime Plus = Self(0)
    comptime Minus = Self(1)
    comptime Unstranded = Self(2)  # "." — no strand concept
    comptime Unknown = Self(3)  # "?" — strand unknown (GFF3)

    @inline(.always)
    def __eq__(self, other: Self) -> Bool:
        return self.value == other.value

    def write_to[w: Writer](self, mut writer: w):
        match self.value:
            case 0:
                writer.write("+")
            case 1:
                writer.write("-")
            case 2:
                writer.write(".")
            case _:
                writer.write("?")


# ---------------------------------------------------------------------------
# SequenceRegion — from ##sequence-region directive
# ---------------------------------------------------------------------------


struct SequenceRegion(Copyable, Movable):
    """Sequence boundary declared by a ##sequence-region directive.

    ##sequence-region seqid start end
    Coordinates are 1-based inclusive, same as GFF3 feature coordinates.
    """

    var seqid: BString
    var region: Interval  # 1-based closed [start, end]

    def __init__(out self, var seqid: BString, region: Interval):
        self.seqid = seqid^
        self.region = region

    def __init__(out self, *, copy: Self):
        self.seqid = copy.seqid.copy()
        self.region = copy.region


# ---------------------------------------------------------------------------
# Gff3View — zero-unsafe_alloc, NOT to be stored
# ---------------------------------------------------------------------------


from blazeseq.errors import ParseContext
from blazeseq.io.fields import unsigned, field_error, feature_score
from blazeseq.errors import ParseError
from blazeseq.io.delimited import DelimitedView
from blazeseq.gff.attributes import Gff3AttributeView
from blazeseq.features.attributes import decode


@fieldwise_init
struct Gff3View[O: ImmOrigin](Copyable, Movable):
    """Borrowed nine-column feature with checked field access."""

    var row: DelimitedView[Self.O, 9]
    var strict: Bool

    def seqid(self) raises ParseError -> String:
        """Return the decoded identifier used by owned records and directives.
        """
        var raw = self.row.get_span(0)
        if memchr(haystack=raw, chr=37) < 0:
            return String(self.raw_seqid())
        return decode[False](raw, self.row.ctx).to_string()

    def raw_seqid(self) -> StringSpan[origin=Self.O]:
        return StringSpan[origin=Self.O](unsafe_from_utf8=self.row.get_span(0))

    def source(self) -> StringSpan[origin=Self.O]:
        return StringSpan[origin=Self.O](unsafe_from_utf8=self.row.get_span(1))

    def feature_type(self) -> StringSpan[origin=Self.O]:
        return StringSpan[origin=Self.O](unsafe_from_utf8=self.row.get_span(2))

    def attributes_span(self) -> Span[Byte, Self.O]:
        return self.row.get_span(8)

    def attributes(self) -> Gff3AttributeView[Self.O]:
        return {self.attributes_span(), self.row.ctx}

    def _coord(self, i: Int) raises ParseError -> UInt64:
        var value = unsigned(self.row.get_span(i), self.row.ctx)
        if value == 0:
            raise field_error(self.row.ctx, "Coordinates must be >= 1")
        return value

    def start(self) raises ParseError -> UInt64:
        return self._coord(3)

    def end(self) raises ParseError -> UInt64:
        return self._coord(4)

    def score(self) raises ParseError -> Optional[Float64]:
        return feature_score(self.row.get_span(5), self.row.ctx)

    def strand(self) raises ParseError -> Optional[Gff3Strand]:
        var data = self.row.get_span(6)
        if len(data) == 1:
            if data[0] == 43:
                return Gff3Strand.Plus
            if data[0] == 45:
                return Gff3Strand.Minus
            if data[0] == 46:
                return Gff3Strand.Unstranded
            if data[0] == 63:
                return Gff3Strand.Unknown
        raise field_error(self.row.ctx, "Invalid strand")

    def phase(self) raises ParseError -> Optional[Byte]:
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

    def start_position(self) raises ParseError -> Position:
        return Position(self.start(), True)

    def end_position(self) raises ParseError -> Position:
        return Position(self.end(), True)

    def interval(self) raises ParseError -> Interval:
        var lo = self.start()
        var hi = self.end()
        if lo > hi:
            raise field_error(self.row.ctx, "Start exceeds end")
        return Interval(Position(lo, True), Position(hi, True), True)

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
        record.Seqid = decode[False](self.row.get_span(0), self.row.ctx)
        record.Source.clear()
        record.Source.extend(self.row.get_span(1))
        record.Type.clear()
        record.Type.extend(self.row.get_span(2))
        record.Start = bounds.start().get()
        record.End = bounds.end().get()
        record.Score = score
        record.Strand = strand
        record.Phase = phase
        record.Attributes = attrs^

    def to_record(self) raises ParseError -> Gff3Record:
        var bounds = self.interval()
        return Gff3Record(
            decode[False](self.row.get_span(0), self.row.ctx),
            BString(self.row.get_span(1)),
            BString(self.row.get_span(2)),
            bounds.start().get(),
            bounds.end().get(),
            self.score(),
            self.strand(),
            self.phase(),
            self._checked_attributes(),
        )


@fieldwise_init
struct Gff3Record(Copyable, Movable, Writable):
    """Single GFF3 feature (owned). Coordinates 1-based inclusive."""

    var Seqid: BString
    var Source: BString
    var Type: BString
    var Start: UInt64
    var End: UInt64
    var Score: Optional[Float64]
    var Strand: Optional[Gff3Strand]
    var Phase: Optional[UInt8]
    var Attributes: Gff3Attributes

    def __init__(out self):
        self = Self(
            BString(),
            BString(),
            BString(),
            0,
            0,
            None,
            None,
            None,
            Gff3Attributes(),
        )

    @inline(.always)
    def seqid(ref self) -> String:
        return self.Seqid.to_string()

    @inline(.always)
    def source(ref self) -> String:
        return self.Source.to_string()

    @inline(.always)
    def feature_type(ref self) -> String:
        return self.Type.to_string()

    def start_position(self) raises -> Position:
        return Position(self.Start)

    def end_position(self) raises -> Position:
        return Position(self.End)

    def interval(self) raises -> Interval:
        return Interval(self.start_position(), self.end_position())

    def get_attribute(ref self, key: String) -> Optional[BString]:
        return self.Attributes.get(key)

    def get_all_attributes(ref self, key: String) -> List[BString]:
        """Return all values for key (for multi-value GFF3 attributes like Parent).
        """
        return self.Attributes.get_all(key)

    def write_to[w: Writer](self, mut writer: w):
        """Write one tab-delimited GFF3 line."""
        _write_encoded(self.Seqid, writer, seqid=True)
        writer.write("\t")
        writer.write(self.Source.to_string())
        writer.write("\t")
        writer.write(self.Type.to_string())
        writer.write("\t")
        writer.write(self.Start)
        writer.write("\t")
        writer.write(self.End)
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


struct TargetAttribute(Copyable, Movable):
    """Structured form of a GFF3 Target attribute value.

    Format: target_id start end [strand]
    Coordinates are 1-based. strand is optional (+/-).
    """

    var target_id: BString
    var start: UInt64
    var end: UInt64
    var strand: Optional[Gff3Strand]

    def __init__(
        out self,
        var target_id: BString,
        start: UInt64,
        end: UInt64,
        strand: Optional[Gff3Strand],
    ):
        self.target_id = target_id^
        self.start = start
        self.end = end
        self.strand = strand

    def __init__(out self, *, copy: Self):
        self.target_id = copy.target_id.copy()
        self.start = copy.start
        self.end = copy.end
        self.strand = copy.strand


@inline(.always)
def _parse_uint64_span(span: Span[UInt8, _]) raises -> UInt64:
    """Parse a span of ASCII decimal digits as UInt64. Raises on empty or invalid.
    """
    return unsigned(span, ParseContext(0, 0, 0))


def parse_target_attribute(value: BString) raises -> TargetAttribute:
    """Parse a decoded Target value, including spaces in the identifier."""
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
        target_id=target_id^, start=start, end=end, strand=strand
    )
