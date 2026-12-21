"""GTF2.2 record types.

GTF (Gene Transfer Format) uses 9 tab-delimited columns with attribute format:
  gene_id "value"; transcript_id "value"; ...
Coordinates are 1-based inclusive. Mandatory attributes: gene_id, transcript_id.
"""

from std.collections import List
from std.collections.string import String, StringSpan
from blazeseq.byte_string import BString
from blazeseq.io.writers import Writer
from blazeseq.features import Position, Interval
from blazeseq.gtf.attributes import GtfAttributes


# ---------------------------------------------------------------------------
# GtfStrand — +, -, or .
# ---------------------------------------------------------------------------


struct GtfStrand(Copyable, Equatable, TrivialRegisterPassable, Writable):
    """Strand of a GTF feature: Plus (+), Minus (-), or Unstranded (.).

    GTF2.2 specification allows + or - only, but . is used in practice
    for features without a defined strand.
    """

    var value: Int8

    @inline(.always)
    def __init__(out self, value: Int8):
        self.value = value

    comptime Plus = Self(0)
    comptime Minus = Self(1)
    comptime Unstranded = Self(
        2
    )  # "." — used in practice for unstranded features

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
# GtfView — zero-unsafe_alloc, NOT to be stored
# ---------------------------------------------------------------------------


from blazeseq.io.fields import unsigned, field_error, feature_score
from blazeseq.errors import ParseError
from blazeseq.io.delimited import DelimitedView
from blazeseq.gtf.attributes import GtfAttributeView


@fieldwise_init
struct GtfView[O: ImmOrigin](Copyable, Movable):
    """Borrowed nine-column feature with checked field access."""

    var row: DelimitedView[Self.O, 9]
    var strict: Bool

    def seqid(self) -> StringSpan[origin=Self.O]:
        """Read the reference sequence identifier in column one."""
        return StringSpan[origin=Self.O](unsafe_from_utf8=self.row.get_span(0))

    def source(self) -> StringSpan[origin=Self.O]:
        """Read the annotation source in column two."""
        return StringSpan[origin=Self.O](unsafe_from_utf8=self.row.get_span(1))

    def feature_type(self) -> StringSpan[origin=Self.O]:
        """Return the feature type in column three."""
        return StringSpan[origin=Self.O](unsafe_from_utf8=self.row.get_span(2))

    def attributes_span(self) -> Span[Byte, Self.O]:
        """Borrow the raw ninth column without decoding or indexing it."""
        return self.row.get_span(8)

    def attributes(self) -> GtfAttributeView[Self.O]:
        """Borrow a lazy attribute view. A single lookup may leave later errors unseen."""
        return {self.attributes_span(), self.row.ctx}

    def _coord(self, i: Int) raises ParseError -> UInt64:
        var value = unsigned(self.row.get_span(i), self.row.ctx)
        if value == 0:
            raise field_error(self.row.ctx, "Coordinates must be >= 1")
        return value

    def start(self) raises ParseError -> UInt64:
        """Read the one-based inclusive start coordinate."""
        return self._coord(3)

    def end(self) raises ParseError -> UInt64:
        """Read the one-based inclusive end coordinate."""
        return self._coord(4)

    def score(self) raises ParseError -> Optional[Float64]:
        """Parse the optional score. An invalid number raises a parse error."""
        return feature_score(self.row.get_span(5), self.row.ctx)

    def strand(self) raises ParseError -> Optional[GtfStrand]:
        """Read the optional strand, checking its format-specific symbols."""
        var data = self.row.get_span(6)
        if len(data) == 1:
            if data[0] == 43:
                return GtfStrand.Plus
            if data[0] == 45:
                return GtfStrand.Minus
            if data[0] == 46:
                return GtfStrand.Unstranded

        raise field_error(self.row.ctx, "Invalid strand")

    def phase(self) raises ParseError -> Optional[Byte]:
        """Parse the optional coding phase. A present value must be 0, 1 or 2."""
        var data = self.row.get_span(7)
        if len(data) == 1:
            if data[0] == 46:
                return None
            if 48 <= data[0] <= 50:
                return data[0] - 48
        raise field_error(self.row.ctx, "Invalid phase")

    def start_position(self) raises ParseError -> Position:
        """Convert the start to a one-based position."""
        return Position(self.start(), True)

    def end_position(self) raises ParseError -> Position:
        """Convert the endpoint to a one-based position."""
        return Position(self.end(), True)

    def interval(self) raises ParseError -> Interval:
        """Build the one-based closed feature interval."""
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

    def _checked_attributes(self) raises ParseError -> GtfAttributes:
        self._required()
        var attrs = self.attributes()._materialize()
        if self.strict:
            if not len(attrs.gene_id):
                raise field_error(self.row.ctx, "gene_id missing")
            if not len(attrs.transcript_id):
                raise field_error(self.row.ctx, "transcript_id missing")
        return attrs^

    def validate(self) raises ParseError:
        """Check all standard fields and their relationships without retaining an owned record."""
        _ = self.interval()
        _ = self.score()
        _ = self.strand()
        _ = self.phase()
        self._required()
        var cursor = self.attributes().items()
        var gene = False
        var transcript = False
        var seen_gene = False
        var seen_transcript = False
        while case .some(pair) = cursor.next_item():
            if self.strict:
                if not seen_gene and pair[0].as_string_slice() == "gene_id":
                    seen_gene = True
                    gene = len(pair[1]) > 0
                if (
                    not seen_transcript
                    and pair[0].as_string_slice() == "transcript_id"
                ):
                    seen_transcript = True
                    transcript = len(pair[1]) > 0
        if self.strict and not gene:
            raise field_error(self.row.ctx, "gene_id missing")
        if self.strict and not transcript:
            raise field_error(self.row.ctx, "transcript_id missing")

    def replace(self, mut record: GtfRecord) raises ParseError:
        """Update existing record storage from this row. Finish using old borrows first."""
        var bounds = self.interval()
        var score = self.score()
        var strand = self.strand()
        var phase = self.phase()
        var attrs = self._checked_attributes()
        record.Seqid.clear()
        record.Seqid.extend(self.row.get_span(0))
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

    def to_record(self) raises ParseError -> GtfRecord:
        """Materialize an independent record before advancing the reader."""
        var bounds = self.interval()
        return GtfRecord(
            BString(self.row.get_span(0)),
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
struct GtfRecord(Copyable, Movable, Writable):
    """Single GTF2.2 feature (owned). Coordinates 1-based inclusive."""

    var Seqid: BString
    var Source: BString
    var Type: BString
    var Start: UInt64
    var End: UInt64
    var Score: Optional[Float64]
    var Strand: Optional[GtfStrand]
    var Phase: Optional[UInt8]
    var Attributes: GtfAttributes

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
            GtfAttributes(BString(), BString()),
        )

    @inline(.always)
    def seqid(ref self) -> String:
        """Read the reference sequence identifier in column one."""
        return self.Seqid.to_string()

    @inline(.always)
    def source(ref self) -> String:
        """Read the annotation source in column two."""
        return self.Source.to_string()

    @inline(.always)
    def feature_type(ref self) -> String:
        """Return the feature type in column three."""
        return self.Type.to_string()

    def start_position(self) -> Position:
        """Convert the start to a one-based position."""
        return Position(self.Start, True)

    def end_position(self) -> Position:
        """Convert the endpoint to a one-based position."""
        return Position(self.End, True)

    def interval(self) -> Interval:
        """Build the one-based closed feature interval."""
        return Interval(
            Position(self.Start, True),
            Position(self.End, True),
            True,
        )

    def get_attribute(ref self, key: String) -> Optional[BString]:
        """Look up the first stored value for this key, or return None."""
        return self.Attributes.get(key)

    def get_all_attributes(ref self, key: String) -> List[BString]:
        """Return all values for key in encounter order (supports duplicate keys).
        """
        return self.Attributes.get_all(key)

    def write_to[w: Writer](self, mut writer: w):
        """Write one tab-delimited GTF line."""
        writer.write(self.Seqid.to_string())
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
