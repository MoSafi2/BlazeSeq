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
from blazeseq.features import Position, Interval, Region, Strand


struct ItemRgb(Copyable, Movable, TrivialRegisterPassable, Writable):
    """BED itemRgb: either black (0) or (r,g,b) each 0-255."""

    var r: UInt8
    """Red channel from 0 to 255."""
    var g: UInt8
    """Green channel from 0 to 255."""
    var b: UInt8
    """Blue channel from 0 to 255."""

    @inline(.always)
    def __init__(out self, r: UInt8, g: UInt8, b: UInt8):
        """Combine three eight-bit color channels in red, green, blue order."""
        self.r = r
        self.g = g
        self.b = b

    @inline(.always)
    def is_black(self) -> Bool:
        """True if 0,0,0 (or the single 0 value)."""
        return self.r == 0 and self.g == 0 and self.b == 0

    def write_to[w: Writer](self, mut writer: w):
        """Write comma-separated red, green and blue values for BED."""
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
struct BedView[O: ImmOrigin, N: Int = 3](Copyable, Movable):
    """Borrow the current BED row. Only the first N columns use BED semantics. For
    BED5 a score of 1001 can pass row framing and then raise on `score()` or
    `validate()`. Extra columns stay opaque.
    """

    var row: DelimitedView[Self.O, 32]
    """Borrowed tab-separated fields and their source location."""
    var strict: Bool
    """Whether to enforce the format’s stricter validation rules."""

    def num_fields(self) -> Int:
        """Count columns in the input row, including extra fields."""
        return len(self.row)

    def chrom(self) raises ParseError -> StringSpan[origin=Self.O]:
        """Borrow the chromosome or contig name. A missing chromosome raises
        ParseError.
        """
        var raw = self.row.get_span(0)
        if not len(raw):
            raise field_error(self.row.ctx, "Missing BED chromosome")
        if self.strict:
            for b in raw:
                if b <= 32 or b > 126:
                    raise field_error(self.row.ctx, "Invalid BED chromosome")
        return StringSpan[origin=Self.O](unsafe_from_utf8=raw)

    def chrom_start(self) raises ParseError -> UInt64:
        """Return the zero-based start offset."""
        return unsigned(self.row.get_span(1), self.row.ctx)

    def chrom_end(self) raises ParseError -> UInt64:
        """Return the exclusive end offset."""
        return unsigned(self.row.get_span(2), self.row.ctx)

    def name(self) -> Optional[StringSpan[origin=Self.O]]:
        """Return the optional BED feature label."""
        comptime if Self.N >= 4:
            return StringSpan[origin=Self.O](
                unsafe_from_utf8=self.row.get_span(3)
            )
        else:
            return None

    def score(self) raises ParseError -> Optional[UInt16]:
        """For BED5 and wider layouts, parse a score from 0 through 1000. Narrower
        layouts return None even with extra columns.
        """
        comptime if Self.N >= 5:
            var value = unsigned(self.row.get_span(4), self.row.ctx)
            if value > 1000:
                raise field_error(self.row.ctx, "BED score exceeds 1000")
            return UInt16(value)
        else:
            return None

    def strand(self) raises ParseError -> Optional[Strand]:
        """Return the strand when specified."""
        comptime if Self.N >= 6:
            return _strand[False](self.row.get_span(5), self.row.ctx)
        else:
            return None

    def thick_start(self) raises ParseError -> Optional[UInt64]:
        """Return the zero-based start of the thick display segment for BED7 and
        wider layouts, otherwise None.
        """
        comptime if Self.N >= 7:
            return unsigned(self.row.get_span(6), self.row.ctx)
        else:
            return None

    def thick_end(self) raises ParseError -> Optional[UInt64]:
        """Return the exclusive end of the thick display segment for BED8 and
        wider layouts, otherwise None.
        """
        comptime if Self.N >= 8:
            return unsigned(self.row.get_span(7), self.row.ctx)
        else:
            return None

    def item_rgb(self) raises ParseError -> Optional[ItemRgb]:
        """Read the BED9 color as three byte components. A single 0 denotes black.
        Narrower layouts return None.
        """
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
        """Return the declared BED12 block count, or None in narrower layouts. Use
        `blocks()` to check the lists.
        """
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
        """Return BED12 sizes and starts in bases. Add chrom_start to each
        relative start to obtain its genomic offset.
        """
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
        """Borrow extra column i or return None for an invalid index.

        Index zero starts immediately after the configured standard columns.
        For a BED3 reader, this exposes the fourth field as uninterpreted bytes.

        ```mojo
        from blazeseq import BedReader

        var reader = BedReader[3]("features.bed")
        if case .some(row) = reader.next_view():
            if case .some(field) = row.extra(0):
                print(len(field))
        ```
        """
        if i < 0 or i >= len(self.row) - Self.N:
            return None
        return self.row.get(Self.N + i)

    def interval(self) raises ParseError -> Interval:
        """Return zero-based bounds with an exclusive end."""
        var lo = self.chrom_start()
        var hi = self.chrom_end()
        if lo > hi:
            raise field_error(self.row.ctx, "BED chromStart exceeds chromEnd")
        return Interval(lo, _validated_end=hi)

    def to_region(self) raises ParseError -> Region:
        """Combine the reference name and half-open bounds into an owned
        region.
        """
        return Region(BString(self.chrom()), self.interval())

    def intersects(self, target: Region) raises -> Bool:
        """Test for at least one shared base on the same reference."""
        return (
            self.chrom() == target.name.as_string_slice()
            and self.interval().intersects(target.bounds)
        )

    def thick_interval(self) raises ParseError -> Optional[Interval]:
        """Return the optional thick display segment as half-open bounds."""
        comptime if Self.N < 8:
            return None
        else:
            var (start, end) = self._thick(self.interval())
            return Interval(start.value(), _validated_end=end.value())

    def validate(self) raises ParseError:
        """Check the selected standard columns, including interval and applicable
        block constraints. Invalid fields raise ParseError with source context.
        Extra columns are opaque.
        """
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
        """Parse the borrowed row into an existing owner. Reuse its storage when
        the previous record is no longer needed.
        """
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
        """Parse and copy the row before advancing. Malformed fields can still
        raise during conversion. Use `replace()` to reuse an existing owner.
        """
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


@fieldwise_init
struct BedRecord(Copyable, Movable, Writable):
    """Own a BED feature with zero-based, half-open coordinates. Scores range
    from 0 to 1000. OtherFields stores columns beyond the selected
    standard width as owned strings.
    """

    var region: Region
    """Reference name and zero-based, half-open bounds."""
    var Name: Optional[BString]
    """Optional feature label from column four."""
    var Score: Optional[UInt16]
    """Optional numeric feature score."""
    var Strand: Optional[Strand]
    """Strand annotation for this feature."""
    var ThickStart: Optional[UInt64]
    """Zero-based start of the thick display segment."""
    var ThickEnd: Optional[UInt64]
    """Exclusive end of the thick display segment."""
    var ItemRgb: Optional[ItemRgb]
    """Feature display color."""
    var BlockSizes: Optional[List[UInt64]]
    """Length of each block in bases."""
    var BlockStarts: Optional[List[UInt64]]
    """Zero-based block offsets relative to chrom_start."""
    var OtherFields: Optional[List[BString]]
    """Additional columns after the standard BED fields."""
    var NumFields: Int
    """Number of columns represented by this record."""

    def __init__(out self):
        """Create an empty destination for read_into() or a view’s replace()
        method.
        """
        self = Self(
            Region(BString(), Interval(0, _validated_end=0)),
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
        """Report the configured number of standard BED columns."""
        if self.OtherFields:
            return self.NumFields - len(self.OtherFields.value())
        return self.NumFields

    @inline(.always)
    def chrom(ref[_] self) -> String:
        """Return the chromosome or contig name."""
        return self.region.name.to_string()

    def interval(self) -> Interval:
        """Return zero-based bounds with an exclusive end."""
        return self.region.bounds

    def chrom_start(self) -> UInt64:
        """Return the zero-based start offset."""
        return self.region.bounds.start()

    def chrom_end(self) -> UInt64:
        """Return the exclusive end offset."""
        return self.region.bounds.end()

    def thick_interval(self) -> Optional[Interval]:
        """Return the optional thick display segment as half-open bounds."""
        if (
            not self.ThickStart
            or not self.ThickEnd
            or self.ThickStart.value() > self.ThickEnd.value()
        ):
            return None
        return Interval(
            self.ThickStart.value(), _validated_end=self.ThickEnd.value()
        )

    def name(ref[_] self) -> Optional[String]:
        """Return the optional BED feature label."""
        if not self.Name:
            return None
        return self.Name.value().to_string()

    @inline(.always)
    def item_rgb(ref self) -> Optional[ItemRgb]:
        """Return the optional display color."""
        if not self.ItemRgb:
            return None
        return Optional(self.ItemRgb.value().copy())

    def block_sizes(ref self) -> Optional[List[UInt64]]:
        """Return block lengths in bases."""
        if self.BlockSizes:
            return Optional(self.BlockSizes.value().copy())
        return None

    def block_starts(ref self) -> Optional[List[UInt64]]:
        """Return block offsets relative to chrom_start."""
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
        var n = self.standard_fields()
        writer.write(
            t"{self.region.name}\t{self.chrom_start()}\t{self.chrom_end()}"
        )
        if n >= 4:
            writer.write("\t")
            if self.Name:
                writer.write(self.Name.value())
            else:
                writer.write(".")
        if n >= 5:
            writer.write(t"\t{self.Score.or_else(0)}")
        if n >= 6:
            var strand = self.Strand.or_else(Strand.Unstranded)
            if strand == Strand.Unknown:
                strand = Strand.Unstranded
            writer.write(t"\t{strand}")
        if n >= 7:
            writer.write(t"\t{self.ThickStart.or_else(self.chrom_start())}")
        if n >= 8:
            writer.write(t"\t{self.ThickEnd.or_else(self.chrom_end())}")
        if n >= 9:
            writer.write("\t")
            if self.ItemRgb:
                writer.write(self.ItemRgb.value())
            else:
                writer.write("0")
        if n >= 12 and self.BlockSizes and self.BlockStarts:
            writer.write(t"\t{len(self.BlockSizes.value())}")
            _write_list(writer, self.BlockSizes.value())
            _write_list(writer, self.BlockStarts.value())
        if self.OtherFields:
            for field in self.OtherFields.value():
                writer.write(t"\t{field}")
        writer.write("\n")


def _write_list[w: Writer](mut writer: w, values: List[UInt64]):
    writer.write("\t")
    for i in range(len(values)):
        if i:
            writer.write(",")
        writer.write(values[i])
