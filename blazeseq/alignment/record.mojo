"""Shared alignment operations and storage. Positions are zero based."""

from blazeseq.bam.fields import _BamQuality, _BamCigar
from blazeseq.bam.decode import _BamBounds, _check_id, _check_position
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
    QualityScores,
    AlignmentSequence,
    AlignmentCigar,
    CigarOperations,
    CigarOp,
    CigarKind,
    _CigarStats,
    AlignmentQuality,
    SAM,
    BAM,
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

    def qname[borrow: ImmOrigin](ref[borrow] self) raises -> Self.Name[borrow]:
        """Borrow the query name."""
        ...

    def reference_name[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> Self.ReferenceName[borrow]:
        """Borrow the resolved reference name."""
        ...

    def mate_reference_name[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> Self.ReferenceName[borrow]:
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
    comptime Quality[borrow: ImmOrigin]: QualityScores
    """Borrowed quality type."""
    comptime Cigar[borrow: ImmOrigin]: CigarOperations
    """Borrowed CIGAR type."""

    def sequence[borrow: ImmOrigin](ref[borrow] self) -> Self.Sequence[borrow]:
        """Borrow bases in stored orientation, indexed as ASCII bytes."""
        ...

    def quality[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> Self.Quality[borrow]:
        """Borrow numeric Phred scores, empty when missing."""
        ...

    def cigar[borrow: ImmOrigin](ref[borrow] self) raises -> Self.Cigar[borrow]:
        """Borrow the logical CIGAR for typed iteration and formatting."""
        ...

    def phred(self, index: Int) raises -> Byte:
        """Read a numeric Phred score by zero-based index."""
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

    def _runs[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> _Runs[Self.Cigar[borrow].Iter]:
        var start = (
            -1 if self.flags().is_unmapped() else self.position().or_else(-1)
        )
        return _Runs(self.cigar().__iter__(), _Coordinates(0, start))

    def project_reference(self, position: Int) raises -> Optional[AlignedPair]:
        """Resolve a reference base, preserving deletions and reference skips.
        """
        return self._runs().project(position, from_query=False)

    def project_query(self, position: Int) raises -> Optional[AlignedPair]:
        """Resolve a stored query offset, preserving insertions and soft clips.
        """
        return self._runs().project(position, from_query=True)

    def query_position(self, reference: Int) raises -> Optional[Int]:
        """Return the paired query offset or None outside aligned bases."""
        if case .some(pair) = self.project_reference(reference):
            return pair.query
        return None

    def reference_position(self, query: Int) raises -> Optional[Int]:
        """Return the paired reference position or None outside aligned bases.
        """
        if case .some(pair) = self.project_query(query):
            return pair.reference
        return None

    def aligned_blocks[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> _Blocks[Self.Cigar[borrow].Iter]:
        """Visit each M, = or X run in stored order, preserving boundaries."""
        return _Blocks(self._runs())

    def aligned_pairs[
        borrow: ImmOrigin
    ](ref[borrow] self, *, include_gaps: Bool = False) raises -> _Pairs[
        Self.Cigar[borrow].Iter
    ]:
        """Visit paired bases lazily. Include I, S, D and N when requested."""
        return _Pairs(
            self._runs(),
            include_gaps,
            _Run(0, 0, CigarOp(0, CigarKind.MATCH)),
            0,
        )

    def alignment_end(self) raises -> Optional[Int]:
        """Return the zero-based exclusive end for a mapped, positioned CIGAR.

        Returns:
            Start plus reference span, including a possible zero span.
            Unmapped rows and rows missing POS or CIGAR return None.
        """
        guard case .some(start) = self.position() else:
            return None
        if self.flags().is_unmapped():
            return None
        var cigar = self.cigar()
        if not len(cigar):
            return None
        return start + cigar.reference_span()

    def overlap_end(self) raises -> Optional[Int]:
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

    def reference_id(self) raises -> Optional[Int]:
        """Return the zero-based dictionary index if available."""
        ...

    def mate_reference_id(self) raises -> Optional[Int]:
        """Return the zero-based mate dictionary index if available."""
        ...

    def position(self) raises -> Optional[Int]:
        """Return the zero-based alignment start if available."""
        ...

    def mapping_quality(self) -> Optional[Byte]:
        """Return MAPQ, treating 255 as unavailable."""
        ...

    def mate_position(self) raises -> Optional[Int]:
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
    # A retained row preserves its encoding and validation state. Pending
    # BAM uses physical field ranges until a logical field is requested.
    case sam
    case bam
    case sam_pending
    case bam_pending

    def packed(self) -> Bool:
        return self == .bam or self == .bam_pending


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
        )

    def quality_view[
        e: Int, o: ImmOrigin
    ](self, data: Span[Byte, o]) -> AlignmentQuality[o, e == SAM]:
        return AlignmentQuality[o, e == SAM](self.scores.get(data))

    def cigar_view[
        e: Int, o: ImmOrigin
    ](self, data: Span[Byte, o]) -> AlignmentCigar[o, e != SAM]:
        return AlignmentCigar[o, e != SAM](self.cigar.get(data), self.stats)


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


trait _EncodedAlignment(Alignment):
    """Encoded rows check each fallible field on access."""

    def _core(self) -> _Core:
        ...

    def _id(self, mate: Bool) raises -> Int:
        ...

    def is_bam(self) -> Bool:
        """Return whether the backing record uses BAM encoding."""
        ...

    def flags(self) -> AlignmentFlags:
        return self._core().flags

    def reference_id(self) raises -> Optional[Int]:
        return _position(self._id(False))

    def mate_reference_id(self) raises -> Optional[Int]:
        return _position(self._id(True))

    def position(self) raises -> Optional[Int]:
        var pos = Int(self._core().pos)
        _check_position(pos)
        return _position(pos)

    def mate_position(self) raises -> Optional[Int]:
        var pos = Int(self._core().mate_pos)
        _check_position(pos)
        return _position(pos)

    def mapping_quality(self) -> Optional[Byte]:
        return _mapq(self._core().mapq)

    def template_length(self) -> Int:
        return Int(self._core().tlen)


@fieldwise_init
struct _NameBounds(ImplicitlyCopyable):
    # The body ends at end. RNAME follows it, then RNEXT if the IDs differ.
    var end: Int
    var mate_start: Int


@fieldwise_init
struct _Packed[h: ImmOrigin, retained: Bool = False](ImplicitlyCopyable):
    """Borrow dictionary locations or keep only the retained name offsets."""

    var bounds: _BamBounds
    var names: _NameBounds if Self.retained else Span[_Slice, Self.h]


@fieldwise_init
struct AlignmentView[
    o: ImmOrigin, h: ImmOrigin = o, encoding: Int = SAM, retained: Bool = False
](ImplicitlyCopyable, _EncodedAlignment, _QueryRow):
    """Immutable borrowed alignment. Retain it with to_record() before advancing.

    Indexing checks the selected score or operation. Ordinary iteration
    checks the whole field first. Use cursor() for incremental checks or
    checked() to reuse a validated field. Use validate() for the entire row.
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
    comptime Quality[borrow: ImmOrigin] = _BamQuality[
        Self.o
    ] if Self.encoding == BAM else AlignmentQuality[
        Self.o, Self.encoding == SAM
    ]
    """Borrowed quality type."""
    comptime Cigar[borrow: ImmOrigin] = _BamCigar[
        Self.o
    ] if Self.encoding == BAM else AlignmentCigar[Self.o, Self.encoding != SAM]
    """Borrowed CIGAR type."""

    comptime _LayoutType = _Packed[
        Self.h, Self.retained
    ] if Self.encoding == BAM else _Layout
    var _data: Span[Byte, Self.o]
    var _layout: Self._LayoutType
    var _references: Span[Byte, Self.h]

    @implicit
    def __init__[
        src: ImmOrigin, e: Int
    ](
        out self: AlignmentView[
            AlignmentRecord[e]._DataOrigin[src], encoding=e, retained=True
        ],
        ref[src] record: AlignmentRecord[e],
    ):
        """Borrow an encoded owner without copying its bytes."""
        self = record.view()

    @inline(.always)
    def _core(self) -> _Core:
        comptime if Self.encoding == BAM:
            return self._layout.bounds.core(self._data)
        else:
            return self._layout.core

    def _id(self, mate: Bool) raises -> Int:
        var id = self._core().mate_id if mate else self._core().ref_id
        comptime if Self.encoding == BAM:
            comptime if Self.retained:
                _check_id(id, self._ref_slice(mate))
            else:
                if id < -1 or id >= len(self._layout.names):
                    raise Error("Invalid BAM reference ID")
        return id

    @inline(.always)
    def _ref_slice(self, mate: Bool) -> _Slice:
        comptime if Self.encoding == BAM:
            var names = self._layout.names
            comptime if Self.retained:
                if mate and self._core().mate_id != self._core().ref_id:
                    return _Slice(names.mate_start, len(self._references))
                return _Slice(names.end, names.mate_start)
            else:
                var id = self._core().mate_id if mate else self._core().ref_id
                if id < 0 or id >= len(names):
                    return _Slice(0, 0)
                return names[id]
        else:
            return self._layout.mate if mate else self._layout.reference

    def is_bam(self) -> Bool:
        return Self.encoding != SAM

    @inline(.always)
    def _checked_layout(self) raises -> _Layout:
        comptime if Self.encoding == BAM:
            return self._layout.bounds.checked(
                self._data,
                self._core(),
                self._ref_slice(False),
                self._ref_slice(True),
            )
        else:
            var layout = self._layout
            if layout.core.storage == .sam_pending:
                _validate_tags(self.raw_tags(), False)
                layout.core.storage = .sam
            return layout

    def qname[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> StringSpan[origin=Self.o]:
        """Borrow the checked query name, empty for an unavailable name."""
        comptime if Self.encoding == BAM:
            return self._layout.bounds.name(self._data).text(self._data)
        else:
            return self._layout.name.text(self._data)

    def reference_name[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> StringSpan[origin=Self.h]:
        """Borrow the reference name, empty when absent."""
        var name = self._ref_slice(False)
        if self.is_bam():
            _check_id(self._core().ref_id, name)
        return name.text(self._references)

    def mate_reference_name[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> StringSpan[origin=Self.h]:
        """Borrow the mate reference name, resolving SAM equals notation."""
        var name = self._ref_slice(True)
        if self.is_bam():
            _check_id(self._core().mate_id, name)
        return name.text(self._references)

    def sequence_length(self) -> Int:
        comptime if Self.encoding == BAM:
            return self._layout.bounds.sequence_length()
        else:
            return self._layout.length

    def sequence[
        borrow: ImmOrigin
    ](ref[borrow] self) -> AlignmentSequence[Self.o, Self.encoding]:
        """Borrow bases in stored orientation, indexed as ASCII bytes."""
        comptime if Self.encoding == BAM:
            var b = self._layout.bounds
            return AlignmentSequence[Self.o, Self.encoding](
                self._data[Int(b.seq) : Int(b.qual)], b.sequence_length()
            )
        else:
            return self._layout.sequence_view[Self.encoding](self._data)

    def quality[borrow: ImmOrigin](ref[borrow] self) -> Self.Quality[borrow]:
        """Borrow scores. BAM checks individual scores on indexing and all on iteration.
        """
        comptime if Self.encoding == BAM:
            var b = self._layout.bounds
            return _BamQuality(self._data[Int(b.qual) : Int(b.aux)])
        else:
            return self._layout.quality_view[Self.encoding](self._data)

    def cigar[borrow: ImmOrigin](ref[borrow] self) raises -> Self.Cigar[borrow]:
        """Resolve CG if necessary. BAM operations are checked on use."""
        comptime if Self.encoding == BAM:
            var b = self._layout.bounds
            var cigar = b.logical_cigar[False](self._data)
            return _BamCigar(cigar.get(self._data), b.sequence_length())
        else:
            return self._layout.cigar_view[Self.encoding](self._data)

    def _uses_cg(self) raises -> Bool:
        comptime if Self.encoding == BAM:
            var b = self._layout.bounds
            return b.logical_cigar[False](self._data).start > Int(b.aux)
        else:
            return (
                self.is_bam()
                and self._layout.cigar.start > self._layout.tags.start
            )

    def validate(self) raises:
        """Finish all deferred checks without copying or decoding the row."""
        _ = self._checked_layout()

    def tags[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> AlignmentTags[Self.o]:
        """Check the complete tag section before exposing any typed field.

        Retain the returned collection for repeated lookups on a deferred row.
        """
        comptime if Self.encoding == BAM:
            _ = self._layout.bounds.logical_cigar[True](self._data)
        else:
            if self._core().storage == .sam_pending:
                _validate_tags(self.raw_tags(), False)
        return AlignmentTags(_checked=self.raw_tags(), packed=self.is_bam())

    def raw_tags(self) -> Span[Byte, Self.o]:
        """Native auxiliary bytes. This intentionally skips deferred checks."""
        comptime if Self.encoding == BAM:
            return self._data[Int(self._layout.bounds.aux) :]
        else:
            return self._layout.tags.get(self._data)

    def _store[e: Int](self, mut record: AlignmentRecord[e]):
        # A query's source and its borrowed row have the same encoding.
        rebind[AlignmentRecord[Self.encoding]](record).replace(self)

    def _store_checked(self, mut record: DecodedAlignment):
        comptime assert (
            Self.encoding != BAM
        ), "Decoded reads require a checked layout"
        debug_assert(
            self._layout.core.storage == .bam
            or self._layout.core.storage == .sam
        )
        record._replace[Self.encoding](
            self._data, self._references, self._layout
        )

    def to_record(self) -> AlignmentRecord[Self.encoding]:
        """Copy this row and referenced names into an independent owner."""
        return AlignmentRecord(self)


struct AlignmentRecord[encoding: Int](Movable, _EncodedAlignment):
    """Reusable encoded alignment. Borrowed fields expire on replacement.

    Use reader.Record() for an empty owner, or AlignmentRecord(row) to
    infer the encoding from a view. Replacement requires the same encoding.
    """

    comptime _LayoutType = _Packed[
        ImmStaticOrigin, True
    ] if Self.encoding == BAM else _Layout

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
        Self._DataOrigin[borrow], Self.encoding
    ]
    """Borrowed sequence type."""
    comptime _View[borrow: ImmOrigin] = AlignmentView[
        Self._DataOrigin[borrow], encoding=Self.encoding, retained=True
    ]
    comptime Quality[borrow: ImmOrigin] = Self._View[borrow].Quality[borrow]
    """Borrowed quality type."""
    comptime Cigar[borrow: ImmOrigin] = Self._View[borrow].Cigar[borrow]
    """Borrowed CIGAR type."""

    var _data: List[Byte]
    var _layout: Self._LayoutType

    def __init__(out self):
        """Create an unmapped record with missing fields."""
        comptime assert Self.encoding == SAM or Self.encoding == BAM
        comptime if Self.encoding == BAM:
            # A minimal, valid BAM body with absent name, bases and qualities.
            self._data = List[Byte](length=34, fill=0)
            for j in range(8):
                self._data[j] = 255
                self._data[20 + j] = 255
            self._data[8] = 2
            self._data[9] = 255
            self._data[14] = 4
            self._data[32] = 42
            self._layout = _Packed[ImmStaticOrigin, True](
                _BamBounds(34, 34, 34, 34), _NameBounds(34, 34)
            )
        else:
            self._data = List[Byte]()
            var missing = _Slice(0, 0)
            self._layout = _Layout(
                missing,
                missing,
                missing,
                _CigarStats(0, 0, 0),
                missing,
                missing,
                missing,
                missing,
                0,
                _Core.missing(),
            )

    def __init__[
        o: ImmOrigin, h: ImmOrigin, e: Int, r: Bool
    ](out self: AlignmentRecord[e], row: AlignmentView[o, h, e, r]):
        """Infer the storage format from a borrowed alignment."""
        self = AlignmentRecord[e]()
        self.replace(row)

    def replace[
        o: ImmOrigin, h: ImmOrigin, r: Bool
    ](mut self, row: AlignmentView[o, h, Self.encoding, r]):
        """Copy an alignment of the same format, reusing this record's storage.
        """
        self._data.clear()
        self._data.extend(row._data)
        comptime if Self.encoding == BAM:
            var end = len(self._data)
            var reference = row._ref_slice(False)
            self._data.extend(reference.get(row._references))
            var split = len(self._data)
            if row._core().ref_id != row._core().mate_id:
                self._data.extend(row._ref_slice(True).get(row._references))
            self._layout = _Packed[ImmStaticOrigin, True](
                row._layout.bounds, _NameBounds(end, split)
            )
        else:
            self._layout = row._layout

    def view(
        self,
    ) -> AlignmentView[
        type_of(Span(self._data)).origin, encoding=Self.encoding, retained=True
    ]:
        """Borrow the retained row until replacement."""
        var data = Span(self._data)
        comptime V = AlignmentView[
            type_of(data).origin, encoding=Self.encoding, retained=True
        ]
        var layout: V._LayoutType
        var end: Int
        comptime if Self.encoding == BAM:
            layout = _Packed[type_of(data).origin, True](
                self._layout.bounds, self._layout.names
            )
            end = self._layout.names.end
        else:
            layout = self._layout
            end = len(data)
        return V(data[:end], layout, data)

    def _core(self) -> _Core:
        return self.view()._core()

    def _id(self, mate: Bool) raises -> Int:
        return self.view()._id(mate)

    def is_bam(self) -> Bool:
        return Self.encoding == BAM

    def sequence_length(self) -> Int:
        return self.view().sequence_length()

    def qname[borrow: ImmOrigin](ref[borrow] self) raises -> Self.Name[borrow]:
        """Borrow the query name, empty for an unavailable name."""
        return self.view().qname()

    def reference_name[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> Self.ReferenceName[borrow]:
        """Borrow the reference name, empty when absent."""
        return self.view().reference_name()

    def mate_reference_name[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> Self.ReferenceName[borrow]:
        """Borrow the mate reference name, resolving SAM equals notation."""
        return self.view().mate_reference_name()

    def sequence[borrow: ImmOrigin](ref[borrow] self) -> Self.Sequence[borrow]:
        """Borrow bases in stored orientation, indexed as ASCII bytes."""
        return self.view().sequence()

    def quality[borrow: ImmOrigin](ref[borrow] self) -> Self.Quality[borrow]:
        """Borrow numeric Phred scores, empty when missing."""
        return self.view().quality()

    def cigar[borrow: ImmOrigin](ref[borrow] self) raises -> Self.Cigar[borrow]:
        """Borrow the logical CIGAR for typed iteration and formatting."""
        return self.view().cigar()

    def validate(self) raises:
        """Finish any deferred checks on the retained encoded bytes."""
        self.view().validate()

    def tags[borrow: ImmOrigin](ref[borrow] self) raises -> Self.Tags[borrow]:
        """Borrow checked tags. Reuse this collection for multiple lookups."""
        return self.view().tags()

    def raw_tags(self) -> Span[Byte, type_of(Span(self._data)).origin]:
        """Native auxiliary bytes. This intentionally skips deferred checks."""
        return self.view().raw_tags()
