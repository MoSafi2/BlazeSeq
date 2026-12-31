"""Shared alignment operations and checked fields."""

from blazeseq.features import Interval, Position, Region
from blazeseq.io import ByteRange

from .fields import (
    AlignmentBases,
    AlignmentCigar,
    AlignmentQuality,
    AlignmentSequence,
    CigarKind,
    CigarOp,
    CigarOperations,
    QualityScores,
    SAM,
    _CigarStats,
)
from .modifications import (
    BaseModificationGroup,
    ModificationError,
    _lookup_modification,
    _parse_modifications,
    _validate_mn,
)
from .projection import AlignedPair, _Blocks, _Pairs, _Run
from .tags import TagCollection


def _write_name(mut writer: Some[Writer], name: Some[Writable & Boolable]):
    if name:
        writer.write(name)
    else:
        writer.write("*")


def _write_field(mut writer: Some[Writer], field: Some[Writable & Sized]):
    if len(field):
        writer.write(field)
    else:
        writer.write("*")


trait Alignment(Writable):
    """Inspect SAM and BAM alignments through the same field accessors.

    Use `next_view()` for a short-lived borrow, `next_record()` to keep
    the encoded row, or `next_decoded()` to validate and edit its fields.
    A successful read of an encoded row can still be followed by a field
    decoding error.

    `start()` uses zero-based offsets. `start_position()` gives the
    one-based SAM coordinate. Use `interval()` for the mapped reference
    span and `overlap_interval()` for index-style overlap tests. An
    insertion-only
    CIGAR at offset 20 has an empty span but overlaps [20, 21).

    Query offsets follow the stored sequence. A deletion or reference skip
    has a reference offset but no query base. Insertions and soft clips
    have query offsets but no reference base.

    ```mojo
    from blazeseq import SamReader

    var reader = SamReader("reads.sam")
    while case .some(row) = reader.next_view():
        if case .some(bounds) = row.interval():
            print(row.qname(), bounds.start(), bounds.end())
    ```
    """

    # Compile-time members
    comptime Name[borrow: ImmOrigin]: Writable & ImplicitlyCopyable & Deinitable
    """Borrowed query name."""
    comptime ReferenceName[borrow: ImmOrigin] = Self.Name[borrow]
    """Reference names share the query name type unless borrowed from a header."""
    comptime Tags[borrow: ImmOrigin]: TagCollection
    """Auxiliary fields in record order."""
    comptime Sequence[borrow: ImmOrigin]: AlignmentBases
    """Borrowed sequence type."""
    comptime Quality[borrow: ImmOrigin]: QualityScores
    """Borrowed quality type."""
    comptime Cigar[borrow: ImmOrigin]: CigarOperations
    """Borrowed CIGAR type."""

    # Required methods
    def qname[borrow: ImmOrigin](ref[borrow] self) raises -> Self.Name[borrow]:
        """Borrow the query name."""
        ...

    def reference_name[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> Self.ReferenceName[borrow]:
        """Borrow the resolved reference name. An empty name denotes a missing
        reference.
        """
        ...

    def mate_reference_name[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> Self.ReferenceName[borrow]:
        """Borrow the resolved mate name. SAM `=` resolves to the current
        reference name.
        """
        ...

    def tags[borrow: ImmOrigin](ref[borrow] self) raises -> Self.Tags[borrow]:
        """Check deferred auxiliary data and borrow the collection. Malformed
        fields can raise even when the row was read successfully.
        """
        ...

    def sequence[borrow: ImmOrigin](ref[borrow] self) -> Self.Sequence[borrow]:
        """Borrow bases in stored orientation, indexed as ASCII bytes."""
        ...

    def quality[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> Self.Quality[borrow]:
        """Borrow numeric Phred scores, empty when missing."""
        ...

    def cigar[borrow: ImmOrigin](ref[borrow] self) raises -> Self.Cigar[borrow]:
        """Borrow logical operations in alignment order. Use `checked()` to
        validate the entire field before repeated access.
        """
        ...

    def flags(self) -> AlignmentFlags:
        """Return the complete SAM flag mask."""
        ...

    def reference_id(self) raises -> Optional[Int]:
        """Return the zero-based dictionary index if available."""
        ...

    def mate_reference_id(self) raises -> Optional[Int]:
        """Return the zero-based mate dictionary index if available."""
        ...

    def start(self) raises -> Optional[Int]:
        """Return the zero-based alignment start if available."""
        ...

    def mapping_quality(self) -> Optional[Byte]:
        """Return MAPQ, treating 255 as unavailable."""
        ...

    def mate_start(self) raises -> Optional[Int]:
        """Return the zero-based mate start if available."""
        ...

    def template_length(self) -> Int:
        """Return the signed template length."""
        ...

    def sequence_length(self) -> Int:
        """Count stored bases, returning zero for missing sequence."""
        return len(self.sequence())

    # Default implementations
    def validate(self) raises:
        """Complete deferred checks on the encoded row without creating an
        editable copy.
        """
        ...

    def _append_native_tags(self, mut dst: List[Byte], binary: Bool) -> Bool:
        """Reuse matching auxiliary encodings only after full validation."""
        return False

    def _expanded_cigar(self) -> Bool:
        return False

    def _display_row(self, mut writer: Some[Writer]):
        """Display a SAM-style row without a newline, checking deferred fields.
        """
        try:
            var name = self.qname()
            var ref_name = self.reference_name()
            var mate = self.mate_reference_name()
            var pos = self.start().or_else(-1) + 1
            var mate_pos = self.mate_start().or_else(-1) + 1
            var mapq = self.mapping_quality().or_else(255)
            var cigar = self.cigar().checked()
            var sequence = self.sequence()
            var quality = self.quality().checked()
            var tags = self.tags()

            comptime assert conforms_to(type_of(name), Boolable)
            comptime assert conforms_to(type_of(mate), Boolable & Equatable)
            _write_name(writer, name)
            writer.write(t"\t{self.flags()}\t")
            _write_name(writer, ref_name)
            writer.write(t"\t{pos}\t{mapq}\t")
            _write_field(writer, cigar)
            writer.write("\t")
            if mate and mate == ref_name:
                writer.write("=")
            else:
                _write_name(writer, mate)
            writer.write(t"\t{mate_pos}\t{self.template_length()}\t")
            _write_field(writer, sequence)
            writer.write("\t")
            _write_field(writer, quality)
            tags._display_tags(writer, leading_tab=True)
        except e:
            writer.write(t"<invalid alignment: {e}>")

    def tag[
        borrow: ImmOrigin
    ](ref[borrow] self, name: StringSpan) raises -> Optional[
        Self.Tags[borrow].Element
    ]:
        """Look up a two-character auxiliary key.

        A missing key returns None. Malformed auxiliary fields can raise during
        lookup. Conversion also raises if the stored type is incompatible.

        ```mojo
        from blazeseq import BamReader

        var reader = BamReader("reads.bam")
        if case .some(row) = reader.next_view():
            if case .some(tag) = row.tag("NM"):
                print(tag.as_int())
        ```
        """
        return self.tags().get(name)

    def base_modifications(
        self,
    ) raises ModificationError -> Optional[List[BaseModificationGroup]]:
        """Decode MM, falling back to Mm only when MM is absent.

        Missing tags return None. When present, MN must be a nonnegative
        integer matching the stored sequence length if SEQ is available.
        Malformed groups raise.

        Positions index the stored sequence. Groups own all returned data
        and remain valid after reader advancement or owner replacement.
        """
        # Validate a deferred section only once across MM, Mm and MN.
        var tags: type_of(self.tags())
        var tag: Optional[type_of(tags).Element]
        try:
            tags = self.tags()
            tag = _lookup_modification(tags, "MM", "Mm")
        except:
            raise ModificationError(.tag_access, None, None)
        if case .some(field) = tag:

            def parse(
                data: Span[Byte, _]
            ) raises ModificationError {imm self, imm tags} -> List[
                BaseModificationGroup
            ]:
                var sequence = self.sequence()
                _validate_mn(tags, len(sequence))
                return _parse_modifications(
                    data, sequence, self.flags().is_reverse()
                )

            return field._with_z_bytes[
                List[BaseModificationGroup], ModificationError
            ](parse, ModificationError(.invalid_tag_type, None, None))
        return None

    def phred(self, index: Int) raises -> Byte:
        """Return the numeric Phred score at a zero-based query offset in stored
        sequence order.
        """
        return self.quality()[index]

    def query_length(self) raises -> Int:
        """Return query bases consumed by the CIGAR, zero when missing.

        Returns:
            Query length including soft clips, even if SEQ is absent.
        """
        return self.cigar().query_length()

    def reference_span(self) raises -> Int:
        """Return reference bases consumed by the CIGAR, zero when missing.

        Returns:
            Reference span including deletions and skips.
        """
        return self.cigar().reference_span()

    def aligned_blocks[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> _Blocks[Self.Cigar[borrow].Iter]:
        """Visit M, = and X runs separately. For `2M1D3M` this yields two blocks
        separated by one reference base. Unmapped rows yield none.
        """
        var start = (
            -1 if self.flags().is_unmapped() else self.start().or_else(-1)
        )
        return _Blocks(
            self.cigar().__iter__(), _Run(0, start, CigarOp(0, CigarKind.MATCH))
        )

    def project_reference(self, position: Int) raises -> Optional[AlignedPair]:
        """Project a zero-based reference offset onto the stored query. For `2M1D`
        starting at 10, offset 12 yields a pair with no query base and 13
        yields None. Invalid positions or CIGARs can raise.
        """
        return self.aligned_blocks().project(position, from_query=False)

    def project_query(self, position: Int) raises -> Optional[AlignedPair]:
        """Map a zero-based offset in the stored sequence to the reference.

        An insertion or soft clip returns a pair whose `reference` is None.
        A position outside the query or an unplaced alignment returns None
        instead of a pair. Use `project_reference()` for the inverse lookup.
        Invalid alignment positions or CIGAR data can raise an error.
        """
        return self.aligned_blocks().project(position, from_query=True)

    def aligned_pairs[
        borrow: ImmOrigin
    ](ref[borrow] self, *, include_gaps: Bool = False) raises -> _Pairs[
        Self.Cigar[borrow].Iter
    ]:
        """Walk query and reference offsets one base at a time in CIGAR order.

        By default, only M, = and X contribute pairs. Use `aligned_blocks()`
        to visit whole runs instead. Unmapped rows and rows without a start
        yield no pairs.

        Args:
            include_gaps: Also yield insertions, soft clips, deletions and skips.

        Returns:
            A lazy iterator borrowing the alignment.

        Raises:
            Error: The alignment position or CIGAR cannot be decoded.

        ```mojo
        from blazeseq import BamReader

        var reader = BamReader("reads.bam")
        if case .some(row) = reader.next_view():
            for pair in row.aligned_pairs(include_gaps=True):
                if not pair.query:
                    print("Deletion or skip at", pair.reference.value())
        ```
        """
        return _Pairs(self.aligned_blocks(), include_gaps, 0)

    def start_position(self) raises -> Optional[Position]:
        """One-based SAM POS, including placed unmapped rows."""
        if case .some(offset) = self.start():
            return Position(_validated=UInt64(offset) + 1)
        return None

    def mate_start_position(self) raises -> Optional[Position]:
        """One-based SAM PNEXT."""
        if case .some(offset) = self.mate_start():
            return Position(_validated=UInt64(offset) + 1)
        return None

    def interval(self) raises -> Optional[Interval]:
        """Return the zero-based half-open interval for a mapped, positioned CIGAR.

        Returns:
            Start and exclusive end, including a possible zero span.
            Unmapped rows and rows missing POS or CIGAR return None.
        """
        guard case .some(start) = self.start() else:
            return None
        if self.flags().is_unmapped():
            return None
        var cigar = self.cigar()
        if not len(cigar):
            return None
        return Interval(
            UInt64(start), _validated_end=UInt64(start + cigar.reference_span())
        )

    def overlap_interval(self) raises -> Optional[Interval]:
        """Return half-open overlap bounds or None without a position. Placed
        unmapped and zero-span rows occupy one base. Use `interval()` for the
        aligned span.
        """
        guard case .some(start) = self.start() else:
            return None
        return Interval(
            UInt64(start), _validated_end=UInt64(start + self._overlap_span())
        )

    def overlap_end(self) raises -> Optional[Int]:
        """Exclusive zero-based end for overlap tests, or None without a
        start.
        """
        guard case .some(start) = self.start() else:
            return None
        return start + self._overlap_span()

    def to_region(self) raises -> Optional[Region]:
        """Combine the reference name and interval. Return None when either
        is unavailable.
        """
        if case .some(bounds) = self.interval():
            var name = String(self.reference_name())
            if name.byte_length() > 0:
                return Region(name, bounds)
        return None

    def intersects(self, target: Region) raises -> Bool:
        """Use indexed overlap semantics, including placed unmapped rows."""
        if case .some(bounds) = self.overlap_interval():
            if bounds.intersects(target.bounds):
                var name = String(self.reference_name())
                return (
                    name.byte_length() > 0
                    and name == target.name.as_string_slice()
                )
        return False

    # Private helpers
    def _overlap_span(self, checked: Optional[Int] = None) raises -> Int:
        if self.flags().is_unmapped():
            return 1
        if case .some(span) = checked:
            return max(1, span)
        return max(1, self.reference_span())


trait _ParsedScalars(Alignment):
    """SAM and decoded records have already checked these fields."""

    def _core(self) -> _Core:
        ...

    def flags(self) -> AlignmentFlags:
        """Return the complete SAM flag mask."""
        return self._core().flags

    def mapping_quality(self) -> Optional[Byte]:
        """Return MAPQ, treating 255 as unavailable."""
        return self._core().mapping_quality()

    def template_length(self) -> Int:
        """Return the signed template length."""
        return Int(self._core().tlen)

    def reference_id(self) -> Optional[Int]:
        """Zero-based dictionary index, absent for * or headerless SAM."""
        return _position(self._core().ref_id)

    def mate_reference_id(self) -> Optional[Int]:
        """Zero-based mate dictionary index when available."""
        return _position(self._core().mate_id)

    def start(self) -> Optional[Int]:
        """Return the zero-based alignment start if available."""
        return _position(Int(self._core().pos))

    def mate_start(self) -> Optional[Int]:
        """Return the zero-based mate start if available."""
        return _position(Int(self._core().mate_pos))


@fieldwise_init
struct AlignmentFlags(Equatable, ImplicitlyCopyable, Writable):
    """SAM bit mask. Mapping state is independent of whether POS is present."""

    # Compile-time members
    comptime PAIRED = Self(0x001)
    """Mask for is_paired()."""
    comptime PROPER_PAIR = Self(0x002)
    """Mask for is_proper_pair()."""
    comptime UNMAPPED = Self(0x004)
    """Mask for is_unmapped()."""
    comptime MATE_UNMAPPED = Self(0x008)
    """Mask for is_mate_unmapped()."""
    comptime REVERSE = Self(0x010)
    """Mask for is_reverse()."""
    comptime MATE_REVERSE = Self(0x020)
    """Mask for is_mate_reverse()."""
    comptime FIRST_SEGMENT = Self(0x040)
    """Mask for is_first_segment()."""
    comptime LAST_SEGMENT = Self(0x080)
    """Mask for is_last_segment()."""
    comptime SECONDARY = Self(0x100)
    """Mask for is_secondary()."""
    comptime QC_FAIL = Self(0x200)
    """Mask for is_qc_fail()."""
    comptime DUPLICATE = Self(0x400)
    """Mask for is_duplicate()."""
    comptime SUPPLEMENTARY = Self(0x800)
    """Mask for is_supplementary()."""

    # Fields
    var bits: UInt16
    """Original 16-bit SAM flag mask."""

    def write_repr_to(self, mut writer: Some[Writer]):
        """Write all flag bits as a decimal integer."""
        self.write_to(writer)

    def write_to(self, mut writer: Some[Writer]):
        """Write the numeric SAM flag mask."""
        writer.write(self.bits)

    # Operators
    def __eq__(self, other: Self) -> Bool:
        """Compare all 16 bits, including reserved bits."""
        return self.bits == other.bits

    def __or__(self, other: Self) -> Self:
        """Combine two flag masks."""
        return Self(self.bits | other.bits)

    def __and__(self, other: Self) -> Self:
        """Keep bits common to both masks."""
        return Self(self.bits & other.bits)

    def __xor__(self, other: Self) -> Self:
        """Keep bits set in exactly one mask."""
        return Self(self.bits ^ other.bits)

    # Public methods
    def contains(self, mask: Self) -> Bool:
        """Return whether every bit in the mask is set."""
        return (self.bits & mask.bits) == mask.bits

    def intersects(self, mask: Self) -> Bool:
        """Return whether any bit in the mask is set."""
        return (self.bits & mask.bits) != 0

    def is_paired(self) -> Bool:
        """Return whether the template has multiple segments."""
        return self.contains(Self.PAIRED)

    def is_proper_pair(self) -> Bool:
        """Return the aligner's proper-pair flag."""
        return self.contains(Self.PROPER_PAIR)

    def is_mate_unmapped(self) -> Bool:
        """Return whether the mate is flagged unmapped."""
        return self.contains(Self.MATE_UNMAPPED)

    def is_mate_reverse(self) -> Bool:
        """Return whether the mate is on the reverse strand."""
        return self.contains(Self.MATE_REVERSE)

    def is_first_segment(self) -> Bool:
        """Return the first-segment flag."""
        return self.contains(Self.FIRST_SEGMENT)

    def is_last_segment(self) -> Bool:
        """Return the last-segment flag."""
        return self.contains(Self.LAST_SEGMENT)

    def is_qc_fail(self) -> Bool:
        """Return whether the read failed vendor quality checks."""
        return self.contains(Self.QC_FAIL)

    def is_unmapped(self) -> Bool:
        """Return the unmapped flag, independent of stored coordinates."""
        return self.contains(Self.UNMAPPED)

    def is_reverse(self) -> Bool:
        """Return whether the sequence is reverse complemented."""
        return self.contains(Self.REVERSE)

    def is_secondary(self) -> Bool:
        """Return the secondary alignment flag."""
        return self.contains(Self.SECONDARY)

    def is_duplicate(self) -> Bool:
        """Return the optical or PCR duplicate flag."""
        return self.contains(Self.DUPLICATE)

    def is_supplementary(self) -> Bool:
        """Return the supplementary alignment flag."""
        return self.contains(Self.SUPPLEMENTARY)

    def is_primary(self) -> Bool:
        """Return true when neither secondary nor supplementary."""
        return not (self.is_secondary() or self.is_supplementary())


@fieldwise_init
struct _Core(ImplicitlyCopyable):
    # BAM stores signed 32-bit coordinates. SAM checks them before narrowing.
    # Dictionary indices stay machine-sized for headerless and text SAM.
    var ref_id: Int
    var mate_id: Int
    var pos: Int32
    var mate_pos: Int32
    var tlen: Int32
    var flags: AlignmentFlags
    var mapq: Byte

    def mapping_quality(self) -> Optional[Byte]:
        if self.mapq == 255:
            return None
        return self.mapq

    @staticmethod
    def missing() -> Self:
        return Self(-1, -1, -1, -1, 0, AlignmentFlags.UNMAPPED, 255)


@fieldwise_init
struct _Layout(ImplicitlyCopyable):
    """SAM field ranges, also used temporarily when materializing checked BAM.

    Reference offsets address the name dictionary for borrowed BAM rows.
    Other offsets are relative to the record, never to its input buffer.
    """

    var name: ByteRange
    var reference: ByteRange
    var cigar: ByteRange
    var stats: _CigarStats
    var mate: ByteRange
    var bases: ByteRange
    var scores: ByteRange
    var tags_start: Int
    var core: _Core

    def sequence_length[e: Int](self) -> Int:
        comptime if e == SAM:
            return self.bases.end - self.bases.start
        # Physical QUAL contains a byte per base even for missing scores.
        return self.tags_start - self.scores.start

    def sequence_view[
        encoding: Int, o: ImmOrigin
    ](self, data: Span[Byte, o]) -> AlignmentSequence[o, encoding]:
        return AlignmentSequence[o, encoding](
            self.bases.get(data),
            self.sequence_length[encoding](),
        )

    def quality_view[
        e: Int, o: ImmOrigin
    ](self, data: Span[Byte, o]) -> AlignmentQuality[o, e == SAM]:
        return AlignmentQuality[o, e == SAM](self.scores.get(data))

    def cigar_view[
        e: Int, o: ImmOrigin
    ](self, data: Span[Byte, o]) -> AlignmentCigar[o, e != SAM]:
        return AlignmentCigar[o, e != SAM](self.cigar.get(data), self.stats)

    def _same_reference(self) -> Bool:
        # Equal *unresolved* SAM IDs can name distinct references. Use the
        # actual slices, which also handle RNEXT "=" without string compares.
        return (
            self.reference.start == self.mate.start
            and self.reference.end == self.mate.end
        )


def _position(value: Int) -> Optional[Int]:
    if value < 0:
        return None
    return value
