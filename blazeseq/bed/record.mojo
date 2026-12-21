"""BED (Browser Extensible Data) record types.

BED uses 0-based, half-open coordinates [chromStart, chromEnd).
Standard BED fields: chrom, chromStart, chromEnd (required), then optional
name, score, strand, thickStart, thickEnd, itemRgb, blockCount, blockSizes, blockStarts.
Columns beyond the selected standard width are preserved as opaque extras.
"""

from std.collections import List
from std.collections.string import String, StringSpan
from blazeseq.byte_string import BString
from blazeseq.io.writers import Writer
from blazeseq.features import Position, Interval


# ---------------------------------------------------------------------------
# Strand
# ---------------------------------------------------------------------------


struct Strand(Copyable, Equatable, TrivialRegisterPassable, Writable):
    """Strand of a BED feature: Plus (+), Minus (-), or Unknown (.).

    When the strand field is absent (BED5 or fewer columns), the enclosing
    Optional[Strand] is None — distinguishable from an explicit '.' which
    yields Optional(Strand.Unknown).
    """

    var value: Int8

    @inline(.always)
    def __init__(out self, value: Int8):
        self.value = value

    comptime Plus = Self(0)
    comptime Minus = Self(1)
    comptime Unknown = Self(2)  # explicit '.' — strand not applicable

    @inline(.always)
    def __eq__(self, other: Self) -> Bool:
        return self.value == other.value

    def write_to[w: Writer](self, mut writer: w):
        match self.value:
            case 0:
                writer.write("+")
            case 1:
                writer.write("-")
            case _:
                writer.write(".")


# ---------------------------------------------------------------------------
# ItemRgb — display color (0 or r,g,b each 0-255)
# ---------------------------------------------------------------------------


struct ItemRgb(Copyable, Movable, TrivialRegisterPassable, Writable):
    """BED itemRgb: either black (0) or (r,g,b) each 0-255."""

    var r: UInt8
    var g: UInt8
    var b: UInt8

    @inline(.always)
    def __init__(out self, r: UInt8, g: UInt8, b: UInt8):
        self.r = r
        self.g = g
        self.b = b

    @inline(.always)
    def is_black(self) -> Bool:
        """True if 0,0,0 (or the single 0 value)."""
        return self.r == 0 and self.g == 0 and self.b == 0

    def write_to[w: Writer](self, mut writer: w):
        writer.write(t"{self.r},{self.g},{self.b}")


def position_try_from(value: UInt64) -> Optional[Position]:
    """Create a Position if value >= 1 (1-based), else None (aligned with noodles_core).
    """
    if value < 1:
        return None
    return Optional(Position(value, True))


def interval_try_from_start_end(
    start: UInt64, end: UInt64
) -> Optional[Interval]:
    """Build an Interval from 1-based start and end (closed [start, end]) if valid.
    """
    if start < 1 or end < 1 or start > end:
        return None
    return Optional(Interval(Position(start, True), Position(end, True), True))


# ---------------------------------------------------------------------------
# BedView — zero-unsafe_alloc, NOT to be stored
# ---------------------------------------------------------------------------


from blazeseq.io.fields import unsigned, field_error
from blazeseq.io.delimited import DelimitedView
from blazeseq.errors import ParseError, ParseContext


def _list(
    span: Span[Byte, _], ctx: ParseContext
) raises ParseError -> List[UInt64]:
    var out = List[UInt64]()
    var start = 0
    for i in range(len(span)):
        if span[i] == 44:
            out.append(unsigned(span[start:i], ctx))
            start = i + 1
    if start < len(span):
        out.append(unsigned(span[start:], ctx))
    return out^


@fieldwise_init
struct BedView[O: ImmOrigin, N: Int = 3](Copyable, Movable):
    """The first N fields are standard. All remaining fields are opaque."""

    var row: DelimitedView[Self.O, 32]
    var strict: Bool

    def num_fields(self) -> Int:
        """Count fields, including extra columns."""
        return len(self.row)

    def chrom(self) raises ParseError -> StringSpan[origin=Self.O]:
        """Read the reference name without interpreting coordinate columns."""
        var raw = self.row.get_span(0)
        if not len(raw):
            raise field_error(self.row.ctx, "Missing BED chromosome")
        if self.strict:
            for b in raw:
                if b <= 32 or b > 126:
                    raise field_error(self.row.ctx, "Invalid BED chromosome")
        return StringSpan[origin=Self.O](unsafe_from_utf8=raw)

    def chrom_start(self) raises ParseError -> UInt64:
        """Parse the zero-based inclusive start coordinate."""
        return unsigned[18446744073709551614](
            self.row.get_span(1), self.row.ctx
        )

    def chrom_end(self) raises ParseError -> UInt64:
        """Parse the exclusive end coordinate."""
        return unsigned(self.row.get_span(2), self.row.ctx)

    def name(self) -> Optional[StringSpan[origin=Self.O]]:
        """Access the optional feature name in BED column four."""
        comptime if Self.N >= 4:
            return StringSpan[origin=Self.O](
                unsafe_from_utf8=self.row.get_span(3)
            )
        else:
            return None

    def score(self) raises ParseError -> Optional[UInt16]:
        """Parse the optional score. An invalid number raises a parse error."""
        comptime if Self.N >= 5:
            var value = unsigned(self.row.get_span(4), self.row.ctx)
            if value > 1000:
                raise field_error(self.row.ctx, "BED score exceeds 1000")
            return UInt16(value)
        else:
            return None

    def strand(self) raises ParseError -> Optional[Strand]:
        """Read the optional strand, checking its format-specific symbols."""
        comptime if Self.N >= 6:
            var data = self.row.get_span(5)
            if len(data) == 1:
                if data[0] == 43:
                    return Strand.Plus
                if data[0] == 45:
                    return Strand.Minus
                if data[0] == 46:
                    return Strand.Unknown
            raise field_error(self.row.ctx, "Invalid BED strand")
        else:
            return None

    def thick_start(self) raises ParseError -> Optional[UInt64]:
        """Read the optional start of the thick region."""
        comptime if Self.N >= 7:
            return unsigned(self.row.get_span(6), self.row.ctx)
        else:
            return None

    def thick_end(self) raises ParseError -> Optional[UInt64]:
        """Read the optional exclusive end of the thick region."""
        comptime if Self.N >= 8:
            return unsigned(self.row.get_span(7), self.row.ctx)
        else:
            return None

    def item_rgb(self) raises ParseError -> Optional[ItemRgb]:
        """Read the optional display color in BED column nine."""
        comptime if Self.N >= 9:
            var rgb = self.row.get_span(8)
            if len(rgb) == 1 and rgb[0] == 48:
                return ItemRgb(0, 0, 0)
            var parts = _list(rgb, self.row.ctx)
            if (
                len(parts) != 3
                or rgb[len(rgb) - 1] == 44
                or parts[0] > 255
                or parts[1] > 255
                or parts[2] > 255
            ):
                raise field_error(self.row.ctx, "Invalid BED RGB")
            return ItemRgb(UInt8(parts[0]), UInt8(parts[1]), UInt8(parts[2]))
        else:
            return None

    def block_count(self) raises ParseError -> Optional[Int]:
        """Read the block count for BED12. Narrower standard widths have no blocks."""
        comptime if Self.N == 12:
            var count = Int(
                unsigned[9223372036854775807](
                    self.row.get_span(9), self.row.ctx
                )
            )
            if count == 0:
                raise field_error(self.row.ctx, "Invalid BED block count")
            return count
        else:
            return None

    def blocks(
        self,
    ) raises ParseError -> Tuple[List[UInt64], List[UInt64]] where Self.N == 12:
        """Parse BED12 sizes and relative starts, checking their count, order and bounds."""
        var n = self.block_count().value()
        var sizes = _list(self.row.get_span(10), self.row.ctx)
        var starts = _list(self.row.get_span(11), self.row.ctx)
        if len(sizes) != n or len(starts) != n or starts[0] != 0:
            raise field_error(
                self.row.ctx, "Invalid BED block lengths or first start"
            )
        var (lo, hi) = self._bounds()
        var width = hi - lo
        var prev: UInt64 = 0
        for i in range(n):
            if starts[i] < prev:
                raise field_error(
                    self.row.ctx,
                    "BED blocks must be sorted and non-overlapping",
                )
            if (
                starts[i] > width
                or sizes[i] > width - starts[i]
                or sizes[i] == 0
            ):
                raise field_error(self.row.ctx, "Invalid BED block extent")
            prev = starts[i] + sizes[i]
        if prev != width:
            raise field_error(self.row.ctx, "BED blocks must end at chromEnd")
        return (sizes^, starts^)

    def extra(self, i: Int) -> Optional[Span[Byte, Self.O]]:
        """Borrow a field by zero-based index after the selected standard columns, or return None."""
        if i < 0 or i >= len(self.row) - Self.N:
            return None
        return self.row.get(Self.N + i)

    def _bounds(self) raises ParseError -> Tuple[UInt64, UInt64]:
        var lo = self.chrom_start()
        var hi = self.chrom_end()
        if lo > hi:
            raise field_error(self.row.ctx, "BED chromStart exceeds chromEnd")
        return lo, hi

    def start_position(self) raises ParseError -> Position:
        """Convert the start to a one-based position."""
        return Position(self.chrom_start() + 1, True)

    def end_position(self) raises ParseError -> Optional[Position]:
        """Convert the endpoint to a one-based position."""
        return position_try_from(self.chrom_end())

    def interval(self) raises ParseError -> Optional[Interval]:
        """Build a closed interval from the endpoints. BED empty spans have no closed extent."""
        var (lo, hi) = self._bounds()
        return interval_try_from_start_end(lo + 1, hi)

    def thick_interval(self) raises ParseError -> Optional[Interval]:
        """Return the closed extent of the thick region when present and nonempty."""
        var start = self.thick_start()
        var end = self.thick_end()
        if not start or not end or start.value() >= end.value():
            return None
        return interval_try_from_start_end(start.value() + 1, end.value())

    def validate(self) raises ParseError:
        """Check all standard fields and their relationships without retaining an owned record."""
        _ = self.chrom()
        var (lo, hi) = self._bounds()
        _ = self.score()
        _ = self.strand()
        _ = self.item_rgb()
        self._check_thick(lo, hi)
        comptime if Self.N == 12:
            _ = self.blocks()

    def _check_thick(self, lo: UInt64, hi: UInt64) raises ParseError:
        if case .some(start) = self.thick_start():
            var end = self.thick_end().or_else(hi)
            if start < lo or start > end or end > hi:
                raise field_error(self.row.ctx, "Invalid BED thick interval")

    def replace(self, mut record: BedRecord) raises ParseError:
        """Update existing record storage from this row. Finish using old borrows first."""
        _ = self.chrom()
        var (lo, hi) = self._bounds()
        var score = self.score()
        var strand = self.strand()
        var rgb = self.item_rgb()
        self._check_thick(lo, hi)
        var thick_start = self.thick_start()
        var thick_end = self.thick_end()
        comptime if Self.N == 12:
            var (sizes, starts) = self.blocks()
            record.BlockSizes = sizes^
            record.BlockStarts = starts^
        else:
            record.BlockSizes = None
            record.BlockStarts = None
        record.Chrom.clear()
        record.Chrom.extend(self.row.get_span(0))
        record.ChromStart = lo
        record.ChromEnd = hi
        record.Score = score
        record.Strand = strand
        record.ThickStart = thick_start
        record.ThickEnd = thick_end
        record.ItemRgb = rgb
        record.NumFields = len(self.row)
        comptime if Self.N >= 4:
            record.Name = BString(self.row.get_span(3))
        else:
            record.Name = None
        if len(self.row) > Self.N:
            var extras = List[BString](capacity=len(self.row) - Self.N)
            for i in range(Self.N, len(self.row)):
                extras.append(BString(self.row.get_span(i)))
            record.OtherFields = extras^
        else:
            record.OtherFields = None

    def to_record(self) raises ParseError -> BedRecord:
        """Materialize an independent record before advancing the reader."""
        comptime if Self.N == 3:
            if len(self.row) == 3:
                _ = self.chrom()
                var (lo, hi) = self._bounds()
                return BedRecord(
                    BString(self.row.get_span(0)),
                    lo,
                    hi,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    3,
                )
        var record = BedRecord()
        self.replace(record)
        return record^


def _comma_sep_u64_list(values: List[UInt64]) -> String:
    """Format list of UInt64 as comma-separated string."""
    var out = String()
    for i in range(len(values)):
        if i > 0:
            out += ","
        out += String(values[i])
    return out^


# ---------------------------------------------------------------------------
# BedRecord — owned, storeable
# ---------------------------------------------------------------------------


@fieldwise_init
struct BedRecord(Copyable, Movable, Writable):
    """Single BED feature (owned). Coordinates are 0-based, half-open.

    score: UInt16 in [0, 1000] per BED spec.
    OtherFields: extra columns beyond the selected standard width, stored as owned strings.
    """

    var Chrom: BString
    var ChromStart: UInt64
    var ChromEnd: UInt64
    var Name: Optional[BString]
    var Score: Optional[UInt16]
    var Strand: Optional[Strand]
    var ThickStart: Optional[UInt64]
    var ThickEnd: Optional[UInt64]
    var ItemRgb: Optional[ItemRgb]
    var BlockSizes: Optional[List[UInt64]]
    var BlockStarts: Optional[List[UInt64]]
    var OtherFields: Optional[List[BString]]
    var NumFields: Int

    def __init__(out self):
        self = Self(
            BString(),
            0,
            0,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            0,
        )

    def standard_fields(self) -> Int:
        """Return the number of columns interpreted as standard BED fields."""
        if self.OtherFields:
            return self.NumFields - len(self.OtherFields.value())
        return self.NumFields

    @inline(.always)
    def chrom(ref[_] self) -> String:
        """Read the reference name without interpreting coordinate columns."""
        return self.Chrom.to_string()

    def start_position(self) -> Position:
        """1-based start of the feature (aligned with noodles_core; BED chromStart → start+1).
        """
        return Position(self.ChromStart + 1, True)

    def end_position(self) -> Optional[Position]:
        """1-based end position (ChromEnd). None for zero-length BED records (ChromEnd == 0).
        """
        if self.ChromEnd == self.ChromStart:
            return None
        return Optional(Position(self.ChromEnd, True))

    def interval(self) -> Optional[Interval]:
        """Feature extent as 1-based closed [ChromStart+1, ChromEnd].
        Returns None for zero-length BED records (ChromEnd == 0).
        BED 0-based half-open [s, e) → 1-based closed [s+1, e].
        """
        if self.ChromEnd == self.ChromStart:
            return None
        return Optional(
            Interval(
                Position(self.ChromStart + 1, True),
                Position(self.ChromEnd, True),
                True,
            )
        )

    def thick_interval(ref self) -> Optional[Interval]:
        """Thick (coding) extent if fields 7–8 present; else None (1-based closed).
        """
        if (
            not self.ThickStart
            or not self.ThickEnd
            or self.ThickStart.value() >= self.ThickEnd.value()
        ):
            return None
        var opt = interval_try_from_start_end(
            self.ThickStart.value() + 1, self.ThickEnd.value()
        )
        if not opt:
            return None
        return Optional(opt.value())

    @inline(.always)
    def name(ref[_] self) -> Optional[String]:
        """Access the optional feature name in BED column four."""
        if not self.Name:
            return None
        return self.Name.value().to_string()

    @inline(.always)
    def item_rgb(ref self) -> Optional[ItemRgb]:
        """Read the optional display color in BED column nine."""
        if not self.ItemRgb:
            return None
        return Optional(self.ItemRgb.value().copy())

    def block_sizes(ref self) -> Optional[List[UInt64]]:
        """Access BED12 block lengths in bases."""
        if self.BlockSizes:
            return Optional(self.BlockSizes.value().copy())
        return None

    def block_starts(ref self) -> Optional[List[UInt64]]:
        """Access BED12 block starts relative to the feature start."""
        if self.BlockStarts:
            return Optional(self.BlockStarts.value().copy())
        return None

    def other_fields(ref self) -> Optional[List[String]]:
        """Return extra columns beyond the standard BED fields, if any."""
        if not self.OtherFields:
            return None
        var out = List[String]()
        var fields = self.OtherFields.value().copy()
        for i in range(len(fields)):
            out.append(fields[i].to_string())
        return Optional(out^)

    def write_to[w: Writer](self, mut writer: w):
        """Write this record as one TAB-delimited line (same column count as parsed).
        """
        self._write_core_fields(writer)
        self._write_name_field(writer)
        self._write_score_field(writer)
        self._write_strand_field(writer)
        self._write_thick_fields(writer)
        self._write_item_rgb_field(writer)
        self._write_block_fields(writer)
        self._write_other_fields(writer)
        writer.write_string("\n")

    def _write_core_fields[w: Writer](ref self, mut writer: w):
        var s = (
            self.Chrom.to_string()
            + "\t"
            + String(self.ChromStart)
            + "\t"
            + String(self.ChromEnd)
        )
        writer.write_string(StringSpan(s))

    def _write_name_field[w: Writer](ref self, mut writer: w):
        if self.standard_fields() < 4:
            return
        var name_str = self.Name.value().to_string() if self.Name else "."
        var s = "\t" + name_str
        writer.write_string(StringSpan(s))

    def _write_score_field[w: Writer](ref self, mut writer: w):
        if self.standard_fields() < 5:
            return
        var score_str = String(self.Score.value()) if self.Score else "0"
        var s = "\t" + score_str
        writer.write_string(StringSpan(s))

    def _write_strand_field[w: Writer](ref self, mut writer: w):
        if self.standard_fields() < 6:
            return
        if self.Strand and self.Strand.value() == Strand.Plus:
            writer.write_string("\t+")
        elif self.Strand and self.Strand.value() == Strand.Minus:
            writer.write_string("\t-")
        else:
            writer.write_string("\t.")

    def _write_thick_fields[w: Writer](ref self, mut writer: w):
        if self.standard_fields() >= 7:
            var thick_start_str = String(
                self.ThickStart.value()
            ) if self.ThickStart else String(self.ChromStart)
            var s = "\t" + thick_start_str
            writer.write_string(StringSpan(s))
        if self.standard_fields() >= 8:
            var thick_end_str = String(
                self.ThickEnd.value()
            ) if self.ThickEnd else String(self.ChromEnd)
            var s = "\t" + thick_end_str
            writer.write_string(StringSpan(s))

    def _write_item_rgb_field[w: Writer](ref self, mut writer: w):
        if self.standard_fields() < 9:
            return
        if self.ItemRgb:
            var rgb = self.ItemRgb.value().copy()
            var s = (
                "\t" + String(rgb.r) + "," + String(rgb.g) + "," + String(rgb.b)
            )
            writer.write_string(StringSpan(s))
        else:
            writer.write_string("\t0")

    def _write_block_fields[w: Writer](ref self, mut writer: w):
        if (
            self.standard_fields() < 12
            or not self.BlockSizes
            or not self.BlockStarts
        ):
            return
        var sizes = self.BlockSizes.value().copy()
        var starts = self.BlockStarts.value().copy()
        var s = (
            "\t"
            + String(len(sizes))
            + "\t"
            + _comma_sep_u64_list(sizes)
            + "\t"
            + _comma_sep_u64_list(starts)
        )
        writer.write_string(StringSpan(s))

    def _write_other_fields[w: Writer](ref self, mut writer: w):
        if not self.OtherFields:
            return
        var fields = self.OtherFields.value().copy()
        for i in range(len(fields)):
            var s = "\t" + fields[i].to_string()
            writer.write_string(StringSpan(s))
