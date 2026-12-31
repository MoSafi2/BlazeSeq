"""GTF2.2 record types.

GTF (Gene Transfer Format) uses 9 tab-delimited columns with attribute format:
  gene_id "value"; transcript_id "value"; ...
Coordinates are 1-based inclusive. Mandatory attributes: gene_id, transcript_id.
"""

from std.collections import List
from std.collections.string import String, StringSpan
from blazeseq.byte_string import BString
from blazeseq.io.writers import Writer
from blazeseq.features.ranges import _strand, _coordinate, _closed_interval
from blazeseq.features import Position, Interval, Region, Strand
from blazeseq.gtf.attributes import GtfAttributes
from blazeseq.io.fields import field_error, feature_score
from blazeseq.errors import ParseError
from blazeseq.io.delimited import DelimitedView
from blazeseq.gtf.attributes import GtfAttributeView


comptime GtfStrand = Strand
"""Alias for `Strand` used for GTF feature orientation."""


@fieldwise_init
struct GtfView[O: ImmOrigin](Copyable, Movable):
    """Borrow the nine fields until the reader advances. Use `validate()` for full
    checks or `to_record()` to retain the parsed feature.
    """

    var row: DelimitedView[Self.O, 9]
    """Borrowed tab-separated fields and their source location."""
    var strict: Bool
    """Whether to enforce the format’s stricter validation rules."""
    var require_frame: Bool
    """Whether validation requires a coding frame for applicable features."""

    def seqid(self) -> StringSpan[origin=Self.O]:
        """Return the reference sequence identifier."""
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

    def attributes(self) -> GtfAttributeView[Self.O]:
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

    def strand(self) raises ParseError -> Optional[GtfStrand]:
        """Return the strand when specified."""
        return _strand[False](self.row.get_span(6), self.row.ctx)

    def phase(self) raises ParseError -> Optional[Byte]:
        """Return a frame of 0, 1 or 2. A dot gives None unless strict frame
        checks require a value for this coding feature.
        """
        var data = self.row.get_span(7)
        if len(data) == 1:
            if data[0] == 46:
                if self.require_frame and (
                    self.feature_type() == "start_codon"
                    or self.feature_type() == "stop_codon"
                    or self.feature_type() == "CDS"
                ):
                    raise field_error(
                        self.row.ctx, "Coding feature requires frame"
                    )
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
        return Region(BString(self.row.get_span(0)), self.interval())

    def intersects(self, target: Region) raises -> Bool:
        """Test for at least one shared base on the same reference."""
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
        """Check the row and raise ParseError with source context for invalid
        data.
        """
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
        """Parse the borrowed row into an existing owner. Reuse its storage when
        the previous record is no longer needed.
        """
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
        """Parse and copy the row before advancing. Malformed fields can still
        raise during conversion. Use `replace()` to reuse an existing owner.
        """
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
struct GtfRecord(Copyable, Movable, Writable):
    """Own a GTF feature and its attributes independently of the reader. Stored
    start and end positions are one-based and inclusive.
    """

    var region: Region
    """Reference name and zero-based, half-open bounds."""
    var Source: BString
    """Program or data source that produced the annotation."""
    var Type: BString
    """Feature classification such as gene or exon."""
    var Score: Optional[Float64]
    """Optional numeric feature score."""
    var Strand: Optional[GtfStrand]
    """Strand annotation for this feature."""
    var Phase: Optional[UInt8]
    """Coding offset in bases, when supplied."""
    var Attributes: GtfAttributes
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
            GtfAttributes(BString(), BString()),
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
        """Return all values for key in encounter order (supports duplicate keys).
        """
        return self.Attributes.get_all(key)

    def write_to[w: Writer](self, mut writer: w):
        """Write one tab-delimited GTF line."""
        writer.write(t"{self.region.name}\t{self.Source}\t{self.Type}\t")
        writer.write(t"{self.start()}\t{self.end()}\t")
        if self.Score:
            writer.write(self.Score.value())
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
