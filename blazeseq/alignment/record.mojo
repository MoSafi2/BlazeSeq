"""Shared alignment operations and storage. Positions are zero based."""

from .projection import AlignedPair, _Blocks, _Coordinates, _Pairs, _Run, _Runs
from .reader import _QueryRow
from .decoded import DecodedAlignment
from .modifications import (
    BaseModificationGroup,
    ModificationError,
    _parse_modifications,
)
from .tags import AlignmentTags, AlignmentTag, TagCollection, _validate_tags
from .fields import (
    AlignmentBases,
    AlignmentBytes,
    AlignmentSequence,
    AlignmentCigar,
    CigarOperations,
    CigarOp,
    CigarKind,
    _CigarStats,
    AlignmentQuality,
    SAM,
    BAM,
    OWNED,
)


@fieldwise_init
struct AlignmentFlags(Equatable, ImplicitlyCopyable):
    """SAM bit mask. Mapping state is independent of whether POS is present."""

    var bits: UInt16
    """Original 16-bit SAM flag mask."""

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


trait Alignment:
    """Common operations on borrowed and owned alignments."""

    comptime Name[borrow: ImmOrigin]: Writable & ImplicitlyCopyable & Deinitable
    """Borrowed query name."""
    comptime ReferenceName[
        borrow: ImmOrigin
    ]: Writable & ImplicitlyCopyable & Deinitable
    """Reference names may borrow a separate header."""
    comptime Tags[borrow: ImmOrigin]: TagCollection
    """Auxiliary fields in record order."""

    def qname[borrow: ImmOrigin](ref[borrow] self) -> Self.Name[borrow]:
        """Borrow the query name."""
        ...

    def reference_name[
        borrow: ImmOrigin
    ](ref[borrow] self) -> Self.ReferenceName[borrow]:
        """Borrow the resolved reference name."""
        ...

    def mate_reference_name[
        borrow: ImmOrigin
    ](ref[borrow] self) -> Self.ReferenceName[borrow]:
        """Borrow the resolved mate reference name."""
        ...

    def tags[borrow: ImmOrigin](ref[borrow] self) raises -> Self.Tags[borrow]:
        """Validate any deferred auxiliary data and borrow the whole collection.
        """
        ...

    def tag[
        borrow: ImmOrigin
    ](ref[borrow] self, name: StringSpan) raises -> Optional[
        Self.Tags[borrow].Iter.Element
    ]:
        """Look up a two-character auxiliary key."""
        return self.tags().get(name)

    def _modification_tag[
        borrow: ImmOrigin
    ](
        ref[borrow] self, standard: StringSpan, legacy: StringSpan
    ) raises ModificationError -> Optional[Self.Tags[borrow].Iter.Element]:
        try:
            return Self._lookup_modification(self.tags(), standard, legacy)
        except:
            raise ModificationError(.tag_access, None, None)

    @staticmethod
    def _lookup_modification[
        T: TagCollection
    ](tags: T, standard: StringSpan, legacy: StringSpan) raises -> Optional[
        T.Iter.Element
    ]:
        """Prefer the standard spelling even when its value is malformed."""
        var tag = tags.get(standard)
        if tag:
            return tag^
        return tags.get(legacy)

    @staticmethod
    def _validate_mn[
        T: TagCollection
    ](tags: T, sequence_length: Int) raises ModificationError:
        """Check MN even when missing SEQ prevents a length comparison."""
        var tag: Optional[T.Iter.Element]
        try:
            tag = tags.get("MN")
        except:
            raise ModificationError(.tag_access, None, None)
        if case .some(field) = tag:
            var recorded: Int
            try:
                recorded = field.as_int()
            except:
                raise ModificationError(.invalid_mn, None, None)
            if recorded < 0:
                raise ModificationError(.invalid_mn, None, None)
            if sequence_length and recorded != sequence_length:
                raise ModificationError(.sequence_length_mismatch, None, None)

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
        var tag: Optional[type_of(tags).Iter.Element]
        try:
            tags = self.tags()
            tag = Self._lookup_modification(tags, "MM", "Mm")
        except:
            raise ModificationError(.tag_access, None, None)
        if case .some(field) = tag:

            def parse(
                data: Span[Byte, _]
            ) raises ModificationError {imm self, imm tags} -> List[
                BaseModificationGroup
            ]:
                var sequence = self.sequence()
                Self._validate_mn(tags, len(sequence))
                return _parse_modifications(
                    data, sequence, self.flags().is_reverse()
                )

            return field._with_z_bytes[
                List[BaseModificationGroup], ModificationError
            ](parse, ModificationError(.invalid_tag_type, None, None))
        return None

    comptime Sequence[borrow: ImmOrigin]: AlignmentBases
    """Borrowed sequence type."""
    comptime Quality[borrow: ImmOrigin]: AlignmentBytes
    """Borrowed quality type."""
    comptime Cigar[borrow: ImmOrigin]: CigarOperations
    """Borrowed CIGAR type."""

    def sequence[borrow: ImmOrigin](ref[borrow] self) -> Self.Sequence[borrow]:
        """Borrow bases in stored orientation, indexed as ASCII bytes."""
        ...

    def quality[borrow: ImmOrigin](ref[borrow] self) -> Self.Quality[borrow]:
        """Borrow numeric Phred scores, empty when missing."""
        ...

    def cigar[borrow: ImmOrigin](ref[borrow] self) -> Self.Cigar[borrow]:
        """Borrow the logical CIGAR for typed iteration and formatting."""
        ...

    def phred(self, index: Int) raises -> Byte:
        """Read a numeric Phred score by zero-based index."""
        return self.quality()[index]

    def query_length(self) -> Int:
        """Return query bases consumed by the CIGAR, zero when missing.

        Returns:
            Query length including soft clips, even if SEQ is absent.
        """
        return self.cigar().query_length()

    def reference_span(self) -> Int:
        """Return reference bases consumed by the CIGAR, zero when missing.

        Returns:
            Reference span including deletions and skips.
        """
        return self.cigar().reference_span()

    def _runs[
        borrow: ImmOrigin
    ](ref[borrow] self) -> _Runs[Self.Cigar[borrow].Iter]:
        var start = (
            -1 if self.flags().is_unmapped() else self.position().or_else(-1)
        )
        return _Runs(self.cigar().__iter__(), _Coordinates(0, start))

    def project_reference(self, position: Int) -> Optional[AlignedPair]:
        """Resolve a reference base, preserving deletions and reference skips.
        """
        return self._runs().project(position, from_query=False)

    def project_query(self, position: Int) -> Optional[AlignedPair]:
        """Resolve a stored query offset, preserving insertions and soft clips.
        """
        return self._runs().project(position, from_query=True)

    def query_position(self, reference: Int) -> Optional[Int]:
        """Return the paired query offset or None outside aligned bases."""
        if case .some(pair) = self.project_reference(reference):
            return pair.query
        return None

    def reference_position(self, query: Int) -> Optional[Int]:
        """Return the paired reference position or None outside aligned bases.
        """
        if case .some(pair) = self.project_query(query):
            return pair.reference
        return None

    def aligned_blocks[
        borrow: ImmOrigin
    ](ref[borrow] self) -> _Blocks[Self.Cigar[borrow].Iter]:
        """Visit each M, = or X run in stored order, preserving boundaries."""
        return _Blocks(self._runs())

    def aligned_pairs[
        borrow: ImmOrigin
    ](ref[borrow] self, *, include_gaps: Bool = False) -> _Pairs[
        Self.Cigar[borrow].Iter
    ]:
        """Visit paired bases lazily. Include I, S, D and N when requested."""
        return _Pairs(
            self._runs(),
            include_gaps,
            _Run(0, 0, CigarOp(0, CigarKind.MATCH)),
            0,
        )

    def alignment_end(self) -> Optional[Int]:
        """Return the zero-based exclusive end for a mapped, positioned CIGAR.

        Returns:
            Start plus reference span, including a possible zero span.
            Unmapped rows and rows missing POS or CIGAR return None.
        """
        guard case .some(start) = self.position() else:
            return None
        if self.flags().is_unmapped() or not len(self.cigar()):
            return None
        return start + self.reference_span()

    def overlap_end(self) -> Optional[Int]:
        """Return the exclusive end for overlap tests, using at least one base.

        Returns:
            None without a position. Placed unmapped rows and zero-span
            rows occupy one base. Other rows use the exact alignment end.
        """
        guard case .some(start) = self.position() else:
            return None
        var span = 0 if self.flags().is_unmapped() else self.reference_span()
        return start + max(1, span)

    def flags(self) -> AlignmentFlags:
        """Return the complete SAM flag mask."""
        ...

    def reference_id(self) -> Optional[Int]:
        """Return the zero-based dictionary index if available."""
        ...

    def mate_reference_id(self) -> Optional[Int]:
        """Return the zero-based mate dictionary index if available."""
        ...

    def position(self) -> Optional[Int]:
        """Return the zero-based alignment start if available."""
        ...

    def mapping_quality(self) -> Optional[Byte]:
        """Return MAPQ, treating 255 as unavailable."""
        ...

    def mate_position(self) -> Optional[Int]:
        """Return the zero-based mate start if available."""
        ...

    def template_length(self) -> Int:
        """Return the signed template length."""
        ...

    def sequence_length(self) -> Int:
        """Count stored bases, returning zero for missing sequence."""
        ...


@fieldwise_init
struct _Slice(ImplicitlyCopyable):
    var start: Int
    var end: Int

    def get[o: ImmOrigin](self, data: Span[Byte, o]) -> Span[Byte, o]:
        return data[self.start : self.end]

    def text[o: ImmOrigin](self, data: Span[Byte, o]) -> StringSpan[origin=o]:
        return StringSpan(unsafe_from_utf8=self.get(data))


enum _Storage(Equatable, TrivialRegisterPassable):
    # Share the previous encoding byte. An encoded copy retains the same
    # validation state, even when it outlives its reader and dictionary.
    case sam
    case bam
    case sam_pending
    case bam_pending

    def packed(self) -> Bool:
        return self == .bam or self == .bam_pending

    def validate(self, data: Span[Byte, _]) raises:
        if self == .bam_pending or self == .sam_pending:
            _validate_tags(data, self == .bam_pending)


@fieldwise_init
struct _Core(ImplicitlyCopyable):
    # Both parsers check signed coordinates and TLEN before narrowing.
    # Dictionary indices stay machine-sized for headerless and text SAM.
    var ref_id: Int
    var mate_id: Int
    var pos: Int32
    var mate_pos: Int32
    var tlen: Int32
    var flags: AlignmentFlags
    var mapq: Byte
    var storage: _Storage

    @staticmethod
    def missing() -> Self:
        return Self(-1, -1, -1, -1, 0, AlignmentFlags.UNMAPPED, 255, .sam)


@fieldwise_init
struct _Layout(ImplicitlyCopyable):
    # Reference offsets address the name dictionary for borrowed BAM rows.
    # Other offsets are relative to the record, never to its input buffer.
    var name: _Slice
    var reference: _Slice
    var cigar: _Slice
    var stats: _CigarStats
    var mate: _Slice
    var bases: _Slice
    var scores: _Slice
    var tags: _Slice
    var length: Int
    var core: _Core

    def _same_reference(self) -> Bool:
        # Equal *unresolved* SAM IDs can name distinct references. Use the
        # actual slices, which also handle RNEXT "=" without string compares.
        return (
            self.reference.start == self.mate.start
            and self.reference.end == self.mate.end
        )

    def sequence_view[
        encoding: Int, o: ImmOrigin
    ](self, data: Span[Byte, o]) -> AlignmentSequence[o, encoding]:
        return AlignmentSequence[o, encoding](
            self.bases.get(data),
            self.length,
            self.core.storage.packed(),
        )

    def quality_view[
        o: ImmOrigin
    ](self, data: Span[Byte, o]) -> AlignmentQuality[o]:
        return AlignmentQuality(
            self.scores.get(data),
            Byte(0 if self.core.storage.packed() else 33),
        )

    def cigar_view[
        o: ImmOrigin
    ](self, data: Span[Byte, o]) -> AlignmentCigar[o]:
        return AlignmentCigar(
            self.cigar.get(data),
            self.core.storage.packed(),
            self.stats,
        )


def _position(value: Int) -> Optional[Int]:
    if value < 0:
        return None
    return value


def _mapq(value: Byte) -> Optional[Byte]:
    if value == 255:
        return None
    return value


trait _AlignmentScalars(Alignment):
    def _core(ref[_] self) -> ref[self] _Core:
        ...

    def flags(self) -> AlignmentFlags:
        """Return the complete SAM flag mask."""
        return self._core().flags

    def reference_id(self) -> Optional[Int]:
        """Zero-based dictionary index, absent for * or headerless SAM."""
        return _position(self._core().ref_id)

    def mate_reference_id(self) -> Optional[Int]:
        """Zero-based mate dictionary index when available."""
        return _position(self._core().mate_id)

    def position(self) -> Optional[Int]:
        """Return the zero-based alignment start if available."""
        return _position(Int(self._core().pos))

    def mate_position(self) -> Optional[Int]:
        """Return the zero-based mate start if available."""
        return _position(Int(self._core().mate_pos))

    def mapping_quality(self) -> Optional[Byte]:
        """Return MAPQ, treating 255 as unavailable."""
        return _mapq(self._core().mapq)

    def template_length(self) -> Int:
        """Return the signed template length."""
        return Int(self._core().tlen)


trait _EncodedAlignment(_AlignmentScalars):
    """Read scalar fields from the validated record layout."""

    def _metadata(ref[_] self) -> ref[self] _Layout:
        ...

    def _core(ref[_] self) -> ref[self] _Core:
        return self._metadata().core

    def _cigar_stats(self) -> _CigarStats:
        return self._metadata().stats

    def _uses_cg(self) -> Bool:
        # Only expanded BAM CIGARs point inside the auxiliary payload.
        ref layout = self._metadata()
        return (
            layout.core.storage.packed()
            and layout.cigar.start > layout.tags.start
        )

    def sequence_length(self) -> Int:
        """Count stored bases, returning zero for missing sequence."""
        return self._metadata().length

    def is_bam(self) -> Bool:
        """Return whether the backing record uses BAM encoding."""
        return self._metadata().core.storage.packed()


@fieldwise_init
struct AlignmentView[o: ImmOrigin, h: ImmOrigin = o, encoding: Int = SAM](
    ImplicitlyCopyable, _EncodedAlignment, _QueryRow
):
    """Immutable borrowed alignment. Retain it with to_record() before advancing.

    Missing fields use empty spans. Use phred() for a numeric score.
    """

    comptime Name[borrow: ImmOrigin] = StringSpan[origin=Self.o]
    """Query name borrowed from record bytes."""
    comptime ReferenceName[borrow: ImmOrigin] = StringSpan[origin=Self.h]
    """Reference names borrowed from the dictionary."""
    comptime Tags[borrow: ImmOrigin] = AlignmentTags[Self.o]
    """Encoded auxiliary fields."""
    comptime Sequence[borrow: ImmOrigin] = AlignmentSequence[
        Self.o, Self.encoding
    ]
    """Borrowed sequence type."""
    comptime Quality[borrow: ImmOrigin] = AlignmentQuality[Self.o]
    """Borrowed quality type."""
    comptime Cigar[borrow: ImmOrigin] = AlignmentCigar[Self.o]
    """Borrowed CIGAR type."""

    var _data: Span[Byte, Self.o]
    var _layout: _Layout
    var _references: Span[Byte, Self.h]

    @implicit
    def __init__[
        src: ImmOrigin
    ](
        out self: AlignmentView[
            AlignmentRecord._DataOrigin[src], encoding=OWNED
        ],
        ref[src] record: AlignmentRecord,
    ):
        """Borrow an encoded owner without copying its bytes."""
        self = record.view()

    def _metadata(ref[_] self) -> ref[self] _Layout:
        return self._layout

    def qname[borrow: ImmOrigin](ref[borrow] self) -> StringSpan[origin=Self.o]:
        """Borrow the query name, empty for an unavailable name."""
        return self._layout.name.text(self._data)

    def reference_name[
        borrow: ImmOrigin
    ](ref[borrow] self) -> StringSpan[origin=Self.h]:
        """Borrow the reference name, empty when absent."""
        return self._layout.reference.text(self._references)

    def mate_reference_name[
        borrow: ImmOrigin
    ](ref[borrow] self) -> StringSpan[origin=Self.h]:
        """Borrow the mate reference name, resolving SAM equals notation."""
        return self._layout.mate.text(self._references)

    def sequence[
        borrow: ImmOrigin
    ](ref[borrow] self) -> AlignmentSequence[Self.o, Self.encoding]:
        """Borrow bases in stored orientation, indexed as ASCII bytes."""
        return self._layout.sequence_view[Self.encoding](self._data)

    def quality[
        borrow: ImmOrigin
    ](ref[borrow] self) -> AlignmentQuality[Self.o]:
        """Borrow numeric Phred scores, empty when missing."""
        return self._layout.quality_view(self._data)

    def cigar[borrow: ImmOrigin](ref[borrow] self) -> AlignmentCigar[Self.o]:
        """Borrow the logical CIGAR for typed iteration and formatting."""
        return self._layout.cigar_view(self._data)

    def validate(self) raises:
        """Finish all deferred checks without copying or decoding the row."""
        self._layout.core.storage.validate(self.raw_tags())

    def tags[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> AlignmentTags[Self.o]:
        """Check the complete tag section before exposing any typed field.

        Retain the returned collection for repeated lookups on a deferred row.
        """
        self.validate()
        return self._checked_tags()

    def _checked_tags(self) -> AlignmentTags[Self.o]:
        comptime if Self.encoding == OWNED:
            return AlignmentTags(_checked=self.raw_tags(), packed=self.is_bam())
        else:
            return AlignmentTags(
                _checked=self.raw_tags(), packed=Self.encoding == BAM
            )

    def raw_tags(self) -> Span[Byte, Self.o]:
        """Native auxiliary bytes. This intentionally skips deferred checks."""
        return self._layout.tags.get(self._data)

    def _store(self, mut record: AlignmentRecord):
        record.replace(self)

    def _store_checked(self, mut record: DecodedAlignment):
        # The reader requested a strict view, so failure is already contextual.
        debug_assert(
            self._layout.core.storage == .bam
            or self._layout.core.storage == .sam
        )
        record._replace(self, self._checked_tags())

    def to_record(self) -> AlignmentRecord:
        """Copy this row and referenced names into an independent owner."""
        return AlignmentRecord(self)


struct AlignmentRecord(Movable, _EncodedAlignment):
    """Reusable encoded alignment. Borrowed fields expire on replacement."""

    # Project the list element origin from a hypothetical borrow of the owner.
    comptime _DataOrigin[borrow: ImmOrigin] = type_of(
        Span(Span[Self, borrow]()[0]._data)
    ).origin
    comptime Name[borrow: ImmOrigin] = StringSpan[
        origin=Self._DataOrigin[borrow]
    ]
    """Query name borrowed from record bytes."""
    comptime ReferenceName[borrow: ImmOrigin] = StringSpan[
        origin=Self._DataOrigin[borrow]
    ]
    """Reference names borrowed from this record."""
    comptime Tags[borrow: ImmOrigin] = AlignmentTags[Self._DataOrigin[borrow]]
    """Encoded auxiliary fields."""
    comptime Sequence[borrow: ImmOrigin] = AlignmentSequence[
        Self._DataOrigin[borrow], OWNED
    ]
    """Borrowed sequence type."""
    comptime Quality[borrow: ImmOrigin] = AlignmentQuality[
        Self._DataOrigin[borrow]
    ]
    """Borrowed quality type."""
    comptime Cigar[borrow: ImmOrigin] = AlignmentCigar[Self._DataOrigin[borrow]]
    """Borrowed CIGAR type."""

    var _data: List[Byte]
    var _layout: _Layout

    def __init__(out self):
        """Create an unmapped record with missing fields."""
        self._data = List[Byte]()
        var missing = _Slice(0, 0)
        self._layout = _Layout(
            name=missing,
            reference=missing,
            cigar=missing,
            stats=_CigarStats(0, 0, 0),
            mate=missing,
            bases=missing,
            scores=missing,
            tags=missing,
            length=0,
            core=_Core.missing(),
        )

    def __init__[
        o: ImmOrigin, h: ImmOrigin, e: Int
    ](out self, row: AlignmentView[o, h, e]):
        """Copy an encoded alignment into independent storage."""
        self = Self()
        self.replace(row)

    def replace[
        o: ImmOrigin, h: ImmOrigin, e: Int
    ](mut self, row: AlignmentView[o, h, e]):
        """Copy an encoded alignment, reusing this record's storage."""
        self._data.clear()
        self._data.extend(row._data)
        var layout = row._layout
        if layout.core.storage.packed():
            # The reader's header can disappear while this owner is retained.
            var same = layout._same_reference()
            var start = len(self._data)
            self._data.extend(layout.reference.get(row._references))
            layout.reference = _Slice(start, len(self._data))
            if same:
                layout.mate = layout.reference
            else:
                start = len(self._data)
                self._data.extend(layout.mate.get(row._references))
                layout.mate = _Slice(start, len(self._data))
        self._layout = layout

    def view(
        self,
    ) -> AlignmentView[type_of(Span(self._data)).origin, encoding=OWNED]:
        """Borrow the retained row until replacement."""
        return AlignmentView[type_of(Span(self._data)).origin, encoding=OWNED](
            # Auxiliary fields end at the encoded record boundary. Retained
            # BAM reference names follow it and belong only to the dictionary.
            Span(self._data)[: self._layout.tags.end],
            self._layout,
            Span(self._data),
        )

    def _metadata(ref[_] self) -> ref[self] _Layout:
        return self._layout

    def qname[borrow: ImmOrigin](ref[borrow] self) -> Self.Name[borrow]:
        """Borrow the query name, empty for an unavailable name."""
        return self._layout.name.text(Span(self._data))

    def reference_name[
        borrow: ImmOrigin
    ](ref[borrow] self) -> Self.ReferenceName[borrow]:
        """Borrow the reference name, empty when absent."""
        return self._layout.reference.text(Span(self._data))

    def mate_reference_name[
        borrow: ImmOrigin
    ](ref[borrow] self) -> Self.ReferenceName[borrow]:
        """Borrow the mate reference name, resolving SAM equals notation."""
        return self._layout.mate.text(Span(self._data))

    def sequence[borrow: ImmOrigin](ref[borrow] self) -> Self.Sequence[borrow]:
        """Borrow bases in stored orientation, indexed as ASCII bytes."""
        return self._layout.sequence_view[OWNED](Span(self._data))

    def quality[borrow: ImmOrigin](ref[borrow] self) -> Self.Quality[borrow]:
        """Borrow numeric Phred scores, empty when missing."""
        return self._layout.quality_view(Span(self._data))

    def cigar[borrow: ImmOrigin](ref[borrow] self) -> Self.Cigar[borrow]:
        """Borrow the logical CIGAR for typed iteration and formatting."""
        return self._layout.cigar_view(Span(self._data))

    def validate(self) raises:
        """Finish any deferred checks on the retained encoded bytes."""
        self._layout.core.storage.validate(self.raw_tags())

    def tags[borrow: ImmOrigin](ref[borrow] self) raises -> Self.Tags[borrow]:
        """Borrow checked tags. Reuse this collection for multiple lookups."""
        self.validate()
        return AlignmentTags(_checked=self.raw_tags(), packed=self.is_bam())

    def raw_tags(self) -> Span[Byte, type_of(Span(self._data)).origin]:
        """Native auxiliary bytes. This intentionally skips deferred checks."""
        return self._layout.tags.get(Span(self._data))
