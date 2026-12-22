"""Reusable, independently owned logical alignment fields."""

from .record import _AlignmentScalars, _Core, AlignmentView, _Slice, _Layout
from .fields import (
    AlignmentSequence,
    AlignmentQuality,
    CigarOp,
    CigarIterator,
    CigarOperations,
    _CheckedOps,
    _CigarStats,
    SAM,
)
from .tags import AlignmentTags
from .decoded_tags import DecodedTag, DecodedTags, _TagStore


@fieldwise_init
struct _Ops[o: ImmOrigin](CigarIterator, IterableOwned, Iterator):
    comptime Element = CigarOp
    comptime IteratorOwnedType = Self

    def __iter__(var self) -> Self:
        return self^

    var ops: Span[CigarOp, Self.o]
    var index: Int

    def __next__(mut self) raises StopIteration -> CigarOp:
        if self.index >= len(self.ops):
            raise StopIteration()
        self.index += 1
        return self.ops[self.index - 1]


@fieldwise_init
struct DecodedCigar[o: ImmOrigin](
    CigarOperations, ImplicitlyCopyable, Writable
):
    """Borrow materialized CIGAR operations in constant time."""

    comptime Iter = _Ops[Self.o]
    """Forward iterator over decoded operations."""

    comptime Checked = Self
    comptime Cursor = _CheckedOps[Self.Iter]

    def checked(self) -> Self:
        return self

    def cursor(self) -> Self.Cursor:
        return Self.Cursor(self.__iter__())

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

    def decode_into(self, mut dst: List[CigarOp]):
        """Copy already materialized operations into reusable storage."""
        dst.clear()
        dst.extend(self._ops)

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


struct DecodedAlignment(Movable, _AlignmentScalars):
    """Own decoded fields, reusing storage across successful reads.

    A new owner represents an unmapped read with missing fields. Borrowed
    names, bases, scores, CIGARs and tags expire when the owner is replaced.
    """

    # type_of is unevaluated. A hypothetical owner borrowed at 'borrow'
    # projects the exact list origins without casting any field's lifetime.
    comptime Sequence[borrow: ImmOrigin] = type_of(
        Span[Self, borrow]()[0].sequence()
    )
    """ASCII bases borrowed from this owner."""
    comptime Quality[borrow: ImmOrigin] = type_of(
        Span[Self, borrow]()[0].quality()
    )
    """Phred scores borrowed from this owner."""
    comptime Cigar[borrow: ImmOrigin] = type_of(Span[Self, borrow]()[0].cigar())
    """Operations borrowed from this owner."""

    comptime Name[borrow: ImmOrigin] = type_of(Span[Self, borrow]()[0].qname())
    """Names share the owner's name storage."""
    comptime ReferenceName[borrow: ImmOrigin] = Self.Name[borrow]
    """Resolved reference names."""
    comptime Tags[borrow: ImmOrigin] = type_of(Span[Self, borrow]()[0].tags())
    """Logical tag collection."""

    var _names: List[Byte]
    var _name: _Slice
    var _reference: _Slice
    var _mate: _Slice
    var _scalars: _Core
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
        self._scalars = _Core.missing()
        self._bases = List[Byte]()
        self._scores = List[Byte]()
        self._ops = List[CigarOp]()
        self._stats = _CigarStats(0, 0, 0)
        self._tags = _TagStore()

    def __init__[
        o: ImmOrigin, h: ImmOrigin, e: Int
    ](out self, row: AlignmentView[o, h, e, _]) raises:
        """Materialize an encoded alignment into independent storage."""
        self = Self()
        self.replace(row)

    def _save(mut self, name: StringSpan) -> _Slice:
        var start = len(self._names)
        self._names.extend(name.as_bytes())
        return _Slice(start, len(self._names))

    def replace[
        o: ImmOrigin, h: ImmOrigin, e: Int
    ](mut self, row: AlignmentView[o, h, e, _]) raises:
        """Validate before replacing any field of the previous alignment."""
        var layout = row._checked_layout()
        self._replace[e](row._data, row._references, layout)

    def _replace[
        e: Int
    ](
        mut self,
        data: Span[Byte, _],
        references: Span[Byte, _],
        layout: _Layout,
    ):
        self._names.clear()
        self._name = self._save(layout.name.text(data))
        self._reference = self._save(layout.reference.text(references))
        self._mate = (
            self._reference if layout._same_reference() else self._save(
                layout.mate.text(references)
            )
        )
        self._scalars = layout.core
        layout.sequence_view[e](data).decode_into(self._bases)
        layout.quality_view[e](data).decode_into(self._scores)
        layout.cigar_view[e](data).decode_into(self._ops)
        self._stats = layout.stats
        self._tags.clear()
        var packed = layout.core.storage.packed()
        var expanded = packed and layout.cigar.start > layout.tags.start
        var tags = AlignmentTags(_checked=layout.tags.get(data), packed=packed)
        for field in tags:
            if expanded and field.name() == "CG":
                continue
            self._tags.append(field)

    def qname[
        borrow: ImmOrigin
    ](ref[borrow] self) -> StringSpan[origin=type_of(Span(self._names)).origin]:
        """Borrow the query name, empty if absent."""
        return StringSpan(unsafe_from_utf8=self._name.get(Span(self._names)))

    def reference_name[
        borrow: ImmOrigin
    ](
        ref[borrow] self,
    ) -> StringSpan[
        origin=type_of(Span(self._names)).origin
    ]:
        """Borrow the resolved reference name."""
        return StringSpan(
            unsafe_from_utf8=self._reference.get(Span(self._names))
        )

    def mate_reference_name[
        borrow: ImmOrigin
    ](
        ref[borrow] self,
    ) -> StringSpan[
        origin=type_of(Span(self._names)).origin
    ]:
        """Borrow the resolved mate reference name."""
        return StringSpan(unsafe_from_utf8=self._mate.get(Span(self._names)))

    def _core(ref[_] self) -> ref[self] _Core:
        return self._scalars

    def sequence_length(self) -> Int:
        """Count stored bases."""
        return len(self._bases)

    def sequence[
        borrow: ImmOrigin
    ](
        ref[borrow] self,
    ) -> AlignmentSequence[
        type_of(Span(self._bases)).origin, SAM
    ]:
        """Borrow ASCII bases in stored orientation."""
        return AlignmentSequence[type_of(Span(self._bases)).origin, SAM](
            Span(self._bases), len(self._bases)
        )

    def quality[
        borrow: ImmOrigin
    ](ref[borrow] self) -> AlignmentQuality[
        type_of(Span(self._scores)).origin, phred33=False
    ]:
        """Borrow numeric Phred scores, empty when absent."""
        return AlignmentQuality[
            type_of(Span(self._scores)).origin, phred33=False
        ](Span(self._scores))

    def cigar[
        borrow: ImmOrigin
    ](ref[borrow] self) -> DecodedCigar[type_of(Span(self._ops)).origin]:
        """Borrow logical operations including expanded long CIGARs."""
        return DecodedCigar(Span(self._ops), self._stats)

    def tags[
        borrow: ImmOrigin
    ](ref[borrow] self) -> DecodedTags[origin_of(self._tags)]:
        """Borrow ordered logical auxiliary fields."""
        return DecodedTags(Pointer(to=self._tags))
