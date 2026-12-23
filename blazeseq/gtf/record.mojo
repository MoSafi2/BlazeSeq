"""GTF2.2 record types.

GTF (Gene Transfer Format) uses 9 tab-delimited columns with attribute format:
  gene_id "value"; transcript_id "value"; ...
Coordinates are 1-based inclusive. Mandatory attributes: gene_id, transcript_id.
"""

from std.collections import List
from std.collections.string import String, StringSpan
from blazeseq.byte_string import BString
from blazeseq.io.writers import Writer
from blazeseq.features.ranges import _strand, _coordinate
from blazeseq.features import Position, Interval, Region, GenomicRegion, Strand
from blazeseq.gtf.attributes import GtfAttributes
from blazeseq.io.fields import field_error, feature_score
from blazeseq.errors import ParseError
from blazeseq.io.delimited import DelimitedView
from blazeseq.gtf.attributes import GtfAttributeView


comptime GtfStrand = Strand


@fieldwise_init
struct GtfView[O: ImmOrigin](Copyable, GenomicRegion, Movable):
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

    def attributes(self) -> GtfAttributeView[Self.O]:
        return {self.attributes_span(), self.row.ctx}

    def start(self) raises ParseError -> UInt64:
        return _coordinate(self.row.get_span(3), self.row.ctx)

    def end(self) raises ParseError -> UInt64:
        return _coordinate(self.row.get_span(4), self.row.ctx)

    def score(self) raises ParseError -> Optional[Float64]:
        return feature_score(self.row.get_span(5), self.row.ctx)

    def strand(self) raises ParseError -> Optional[GtfStrand]:
        return _strand[False](self.row.get_span(6), self.row.ctx)

    def phase(self) raises ParseError -> Optional[Byte]:
        var data = self.row.get_span(7)
        if len(data) == 1:
            if data[0] == 46:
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
        return Region(BString(self.row.get_span(0)), self.interval())

    def intersects(self, target: Region) raises -> Bool:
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
        var bounds = self.interval()
        var score = self.score()
        var strand = self.strand()
        var phase = self.phase()
        var attrs = self._checked_attributes()
        record.region.name.clear()
        record.region.name.extend(self.row.get_span(0))
        record.Source.clear()
        record.Source.extend(self.row.get_span(1))
        record.Type.clear()
        record.Type.extend(self.row.get_span(2))
        record.region.bounds = bounds
        record.Score = score
        record.Strand = strand
        record.Phase = phase
        record.Attributes = attrs^

    def to_record(self) raises ParseError -> GtfRecord:
        var bounds = self.interval()
        return GtfRecord(
            Region(BString(self.row.get_span(0)), bounds),
            BString(self.row.get_span(1)),
            BString(self.row.get_span(2)),
            self.score(),
            self.strand(),
            self.phase(),
            self._checked_attributes(),
        )


@fieldwise_init
struct GtfRecord(Copyable, GenomicRegion, Movable, Writable):
    """Single GTF2.2 feature (owned). Coordinates 1-based inclusive."""

    var region: Region
    var Source: BString
    var Type: BString
    var Score: Optional[Float64]
    var Strand: Optional[GtfStrand]
    var Phase: Optional[UInt8]
    var Attributes: GtfAttributes

    def __init__(out self):
        self = Self(
            Region(BString(), Interval(0, 0, True)),
            BString(),
            BString(),
            None,
            None,
            None,
            GtfAttributes(BString(), BString()),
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
        """Return all values for key in encounter order (supports duplicate keys).
        """
        return self.Attributes.get_all(key)

    def write_to[w: Writer](self, mut writer: w):
        """Write one tab-delimited GTF line."""
        writer.write(self.region.name.to_string())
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
        if self.Strand and self.Strand.value() != GtfStrand.Unknown:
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
