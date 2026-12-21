"""Reusable, independently owned logical alignment fields."""

from blazeseq.errors import ParseError, _report_diagnostic
from .record import AlignmentFlags, AlignmentView, _Slice
from .fields import (
    AlignmentSequence,
    AlignmentQuality,
    CigarOp,
    CigarIterator,
    CigarOperations,
    _CigarStats,
    SAM,
)
from .decoded_tags import DecodedTag, DecodedTags, _TagStore


@fieldwise_init
struct _Ops[o: ImmOrigin](CigarIterator, Iterator):
    comptime Element = CigarOp
    var ops: Span[CigarOp, Self.o]
    var index: Int

    def __next__(mut self) raises StopIteration -> CigarOp:
        if self.index >= len(self.ops):
            raise StopIteration()
        self.index += 1
        return self.ops[self.index - 1]


@fieldwise_init
struct DecodedCigar[o: ImmOrigin](CigarOperations, ImplicitlyCopyable):
    """Borrow materialized CIGAR operations in constant time."""

    comptime Iter = _Ops[Self.o]
    """Forward iterator over decoded operations."""

    var _ops: Span[CigarOp, Self.o]
    var _stats: _CigarStats

    def __len__(self) -> Int:
        """Return the number of logical operations."""
        return len(self._ops)

    def __getitem__(self, i: Int) raises -> CigarOp:
        """Read a zero-based operation by value."""
        if i < 0 or i >= len(self):
            raise Error("Invalid CIGAR index")
        return self._ops[i]

    def __iter__(self) -> Self.Iter:
        """Yield operations in stored order."""
        return Self.Iter(self._ops, 0)

    def query_length(self) -> Int:
        """Count query bases consumed, including soft clips."""
        return self._stats.query

    def reference_span(self) -> Int:
        """Count reference bases consumed, including skips."""
        return self._stats.span

    def write_to[w: Writer](self, mut writer: w):
        """Write the logical CIGAR string."""
        for op in self:
            writer.write(op)


struct DecodedAlignment(Movable):
    """Own decoded fields, reusing storage across successful reads.

    A new owner represents an unmapped read with missing fields. Borrowed
    names, bases, scores, CIGARs and tags expire when the owner is replaced.
    """

    var _names: List[Byte]
    var _name: _Slice
    var _reference: _Slice
    var _mate: _Slice
    var _flags: AlignmentFlags
    var _ref_id: Optional[Int]
    var _mate_id: Optional[Int]
    var _position: Optional[Int]
    var _mate_position: Optional[Int]
    var _mapq: Optional[Byte]
    var _tlen: Int
    var _bases: List[Byte]
    var _scores: List[Byte]
    var _ops: List[CigarOp]
    var _stats: _CigarStats
    var _tags: _TagStore

    def __init__(out self):
        """Create an empty reusable alignment."""
        self._names = List[Byte]()
        self._name = _Slice(0, 0)
        self._reference = _Slice(0, 0)
        self._mate = _Slice(0, 0)
        self._flags = AlignmentFlags.UNMAPPED
        self._ref_id = None
        self._mate_id = None
        self._position = None
        self._mate_position = None
        self._mapq = None
        self._tlen = 0
        self._bases = List[Byte]()
        self._scores = List[Byte]()
        self._ops = List[CigarOp]()
        self._stats = _CigarStats(0, 0, 0)
        self._tags = _TagStore()

    def _save(mut self, name: StringSpan) -> _Slice:
        var start = len(self._names)
        self._names.extend(name.as_bytes())
        return _Slice(start, len(self._names))

    def replace[
        o: ImmOrigin, h: ImmOrigin, e: Int
    ](mut self, ref row: AlignmentView[o, h, e]):
        """Materialize a validated borrowed row or an AlignmentRecord view."""
        self._names.clear()
        self._name = self._save(row.qname())
        self._reference = self._save(row.reference_name())
        self._mate = self._save(row.mate_reference_name())
        self._flags = row.flags()
        self._ref_id = row.reference_id()
        self._mate_id = row.mate_reference_id()
        self._position = row.position()
        self._mate_position = row.mate_position()
        self._mapq = row.mapping_quality()
        self._tlen = row.template_length()
        row.sequence().decode_into(self._bases)
        row.quality().decode_into(self._scores)
        row.cigar().decode_into(self._ops)
        self._stats = row._layout.stats
        self._tags.clear()
        # A logical long CIGAR lives inside the auxiliary payload. Omit
        # only its consumed CG tag, retaining ordinary CG fields.
        var expanded = (
            row.is_bam() and row._layout.cigar.start > row._layout.tags.start
        )
        for field in row.tags():
            if expanded and field.name() == "CG":
                continue
            self._tags.append(field)

    def qname(self) -> StringSpan[origin=type_of(Span(self._names)).origin]:
        """Borrow the query name, empty if absent."""
        return StringSpan(unsafe_from_utf8=self._name.get(Span(self._names)))

    def reference_name(
        self,
    ) -> StringSpan[origin=type_of(Span(self._names)).origin]:
        """Borrow the resolved reference name."""
        return StringSpan(
            unsafe_from_utf8=self._reference.get(Span(self._names))
        )

    def mate_reference_name(
        self,
    ) -> StringSpan[origin=type_of(Span(self._names)).origin]:
        """Borrow the resolved mate reference name."""
        return StringSpan(unsafe_from_utf8=self._mate.get(Span(self._names)))

    def flags(self) -> AlignmentFlags:
        """Return the original flags."""
        return self._flags

    def reference_id(self) -> Optional[Int]:
        """Return the dictionary index when available."""
        return self._ref_id

    def mate_reference_id(self) -> Optional[Int]:
        """Return the mate dictionary index when available."""
        return self._mate_id

    def position(self) -> Optional[Int]:
        """Return the zero-based start when available."""
        return self._position

    def mate_position(self) -> Optional[Int]:
        """Return the zero-based mate start when available."""
        return self._mate_position

    def mapping_quality(self) -> Optional[Byte]:
        """Return MAPQ, absent for 255."""
        return self._mapq

    def template_length(self) -> Int:
        """Return signed TLEN."""
        return self._tlen

    def sequence_length(self) -> Int:
        """Count stored bases."""
        return len(self._bases)

    def sequence(
        self,
    ) -> AlignmentSequence[type_of(Span(self._bases)).origin, SAM]:
        """Borrow ASCII bases in stored orientation."""
        return AlignmentSequence[type_of(Span(self._bases)).origin, SAM](
            Span(self._bases), len(self._bases), False
        )

    def quality(self) -> AlignmentQuality[type_of(Span(self._scores)).origin]:
        """Borrow numeric Phred scores, empty when absent."""
        return AlignmentQuality(Span(self._scores), 0)

    def phred(self, index: Int) raises -> Byte:
        """Read a zero-based numeric quality."""
        return self.quality()[index]

    def cigar(self) -> DecodedCigar[type_of(Span(self._ops)).origin]:
        """Borrow logical operations including expanded long CIGARs."""
        return DecodedCigar(Span(self._ops), self._stats)

    def query_length(self) -> Int:
        """Return query bases consumed by the CIGAR."""
        return self._stats.query

    def reference_span(self) -> Int:
        """Return reference bases consumed by the CIGAR."""
        return self._stats.span

    def alignment_end(self) -> Optional[Int]:
        """Return the exclusive end when positioned, mapped and carrying a CIGAR.
        """
        if (
            not self._position
            or self._flags.is_unmapped()
            or not len(self._ops)
        ):
            return None
        return self._position.value() + self.reference_span()

    def overlap_end(self) -> Optional[Int]:
        """Return the exclusive end for overlap tests."""
        if not self._position:
            return None
        var span = 0 if self._flags.is_unmapped() else self.reference_span()
        return self._position.value() + max(1, span)

    def tags(self) -> DecodedTags[origin_of(self._tags)]:
        """Borrow ordered logical auxiliary fields."""
        return DecodedTags(Pointer(to=self._tags))

    def tag(
        self, name: StringSpan
    ) raises -> Optional[DecodedTag[origin_of(self._tags)]]:
        """Look up a logical auxiliary field by name."""
        return self.tags().get(name)


trait _DecodedReader(Movable):
    """Common checked and convenience APIs for readers and indexed queries."""

    def read_decoded_into(
        mut self, mut record: DecodedAlignment
    ) raises ParseError -> Bool:
        """Replace the owner on success. EOF and parse failures preserve it."""
        ...

    def next_decoded(mut self) raises ParseError -> Optional[DecodedAlignment]:
        """Read an independent decoded owner, returning None at clean EOF."""
        var record = DecodedAlignment()
        if self.read_decoded_into(record):
            return record^
        return None

    def decoded_records[
        src: MutOrigin
    ](ref[src] self) -> _DecodedRecords[Self, src]:
        """Yield independent decoded alignments. Report a parse error and stop.
        """
        return _DecodedRecords(Pointer(to=self))


@fieldwise_init
struct _DecodedRecords[R: _DecodedReader, o: MutOrigin](
    IterableOwned, Iterator
):
    comptime Element = DecodedAlignment
    comptime IteratorOwnedType = Self
    var src: Pointer[Self.R, Self.o]

    def __iter__(var self) -> Self:
        return self^

    def __next__(mut self) raises StopIteration -> DecodedAlignment:
        try:
            var item = self.src[].next_decoded()
            if item:
                return item.take()
        except err:
            _report_diagnostic(err)
        raise StopIteration()
