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
from blazeseq.features.ranges import _strand
from blazeseq.features import Position, Interval, Region, GenomicRegion, Strand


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
struct BedView[O: ImmOrigin, N: Int = 3](Copyable, GenomicRegion, Movable):
    """The first N fields are standard. All remaining fields are opaque."""

    var row: DelimitedView[Self.O, 32]
    var strict: Bool

    def num_fields(self) -> Int:
        return len(self.row)

    def chrom(self) raises ParseError -> StringSpan[origin=Self.O]:
        var raw = self.row.get_span(0)
        if not len(raw):
            raise field_error(self.row.ctx, "Missing BED chromosome")
        if self.strict:
            for b in raw:
                if b <= 32 or b > 126:
                    raise field_error(self.row.ctx, "Invalid BED chromosome")
        return StringSpan[origin=Self.O](unsafe_from_utf8=raw)

    def chrom_start(self) raises ParseError -> UInt64:
        return unsigned(self.row.get_span(1), self.row.ctx)

    def chrom_end(self) raises ParseError -> UInt64:
        return unsigned(self.row.get_span(2), self.row.ctx)

    def name(self) -> Optional[StringSpan[origin=Self.O]]:
        comptime if Self.N >= 4:
            return StringSpan[origin=Self.O](
                unsafe_from_utf8=self.row.get_span(3)
            )
        else:
            return None

    def score(self) raises ParseError -> Optional[UInt16]:
        comptime if Self.N >= 5:
            var value = unsigned(self.row.get_span(4), self.row.ctx)
            if value > 1000:
                raise field_error(self.row.ctx, "BED score exceeds 1000")
            return UInt16(value)
        else:
            return None

    def strand(self) raises ParseError -> Optional[Strand]:
        comptime if Self.N >= 6:
            return _strand[False](self.row.get_span(5), self.row.ctx)
        else:
            return None

    def thick_start(self) raises ParseError -> Optional[UInt64]:
        comptime if Self.N >= 7:
            return unsigned(self.row.get_span(6), self.row.ctx)
        else:
            return None

    def thick_end(self) raises ParseError -> Optional[UInt64]:
        comptime if Self.N >= 8:
            return unsigned(self.row.get_span(7), self.row.ctx)
        else:
            return None

    def item_rgb(self) raises ParseError -> Optional[ItemRgb]:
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
        var n = self.block_count().value()
        var sizes = _list(self.row.get_span(10), self.row.ctx)
        var starts = _list(self.row.get_span(11), self.row.ctx)
        if len(sizes) != n or len(starts) != n or starts[0] != 0:
            raise field_error(
                self.row.ctx, "Invalid BED block lengths or first start"
            )
        var bounds = self.interval()
        var width = bounds.length()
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
        if i < 0 or i >= len(self.row) - Self.N:
            return None
        return self.row.get(Self.N + i)

    def interval(self) raises ParseError -> Interval:
        var lo = self.chrom_start()
        var hi = self.chrom_end()
        if lo > hi:
            raise field_error(self.row.ctx, "BED chromStart exceeds chromEnd")
        return Interval(lo, hi, True)

    def to_region(self) raises ParseError -> Region:
        return Region(BString(self.chrom()), self.interval())

    def intersects(self, target: Region) raises -> Bool:
        return (
            self.chrom() == target.name.as_string_slice()
            and self.interval().intersects(target.bounds)
        )

    def start_position(self) raises ParseError -> Optional[Position]:
        return self.interval().start_position()

    def end_position(self) raises ParseError -> Optional[Position]:
        return self.interval().end_position()

    def thick_interval(self) raises ParseError -> Optional[Interval]:
        comptime if Self.N < 8:
            return None
        else:
            var (start, end) = self._thick(self.interval())
            return Interval(start.value(), end.value(), True)

    def validate(self) raises ParseError:
        _ = self.chrom()
        var bounds = self.interval()
        _ = self.score()
        _ = self.strand()
        _ = self.item_rgb()
        _ = self._thick(bounds)
        comptime if Self.N == 12:
            _ = self.blocks()

    def _thick(
        self, bounds: Interval
    ) raises ParseError -> Tuple[Optional[UInt64], Optional[UInt64]]:
        # BED7 supplies only the start. Preserve the missing end on output.
        var start = self.thick_start()
        var end = self.thick_end()
        if case .some(lo) = start:
            var hi = end.or_else(bounds.end())
            if lo < bounds.start() or lo > hi or hi > bounds.end():
                raise field_error(self.row.ctx, "Invalid BED thick interval")
        return start, end

    def replace(self, mut record: BedRecord) raises ParseError:
        _ = self.chrom()
        var bounds = self.interval()
        var score = self.score()
        var strand = self.strand()
        var rgb = self.item_rgb()
        var (thick_start, thick_end) = self._thick(bounds)
        comptime if Self.N == 12:
            var (sizes, starts) = self.blocks()
            record.BlockSizes = sizes^
            record.BlockStarts = starts^
        else:
            record.BlockSizes = None
            record.BlockStarts = None
        record.region.name.clear()
        record.region.name.extend(self.row.get_span(0))
        record.region.bounds = bounds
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
        comptime if Self.N == 3:
            if len(self.row) == 3:
                _ = self.chrom()
                var bounds = self.interval()
                return BedRecord(
                    Region(BString(self.row.get_span(0)), bounds),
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
struct BedRecord(Copyable, GenomicRegion, Movable, Writable):
    """Single BED feature (owned). Coordinates are 0-based, half-open.

    score: UInt16 in [0, 1000] per BED spec.
    OtherFields: extra columns beyond the selected standard width, stored as owned strings.
    """

    var region: Region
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
            Region(BString(), Interval(0, 0, True)),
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
        if self.OtherFields:
            return self.NumFields - len(self.OtherFields.value())
        return self.NumFields

    @inline(.always)
    def chrom(ref[_] self) -> String:
        return self.region.name.to_string()

    def interval(self) -> Interval:
        return self.region.bounds

    def intersects(self, target: Region) -> Bool:
        return self.region.intersects(target)

    def chrom_start(self) -> UInt64:
        return self.region.bounds.start()

    def chrom_end(self) -> UInt64:
        return self.region.bounds.end()

    def start_position(self) -> Optional[Position]:
        return self.interval().start_position()

    def end_position(self) -> Optional[Position]:
        return self.interval().end_position()

    def thick_interval(self) -> Optional[Interval]:
        if (
            not self.ThickStart
            or not self.ThickEnd
            or self.ThickStart.value() > self.ThickEnd.value()
        ):
            return None
        return Interval(self.ThickStart.value(), self.ThickEnd.value(), True)

    def name(ref[_] self) -> Optional[String]:
        if not self.Name:
            return None
        return self.Name.value().to_string()

    @inline(.always)
    def item_rgb(ref self) -> Optional[ItemRgb]:
        if not self.ItemRgb:
            return None
        return Optional(self.ItemRgb.value().copy())

    def block_sizes(ref self) -> Optional[List[UInt64]]:
        if self.BlockSizes:
            return Optional(self.BlockSizes.value().copy())
        return None

    def block_starts(ref self) -> Optional[List[UInt64]]:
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
            self.region.name.to_string()
            + "\t"
            + String(self.chrom_start())
            + "\t"
            + String(self.chrom_end())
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
            ) if self.ThickStart else String(self.chrom_start())
            var s = "\t" + thick_start_str
            writer.write_string(StringSpan(s))
        if self.standard_fields() >= 8:
            var thick_end_str = String(
                self.ThickEnd.value()
            ) if self.ThickEnd else String(self.chrom_end())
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
