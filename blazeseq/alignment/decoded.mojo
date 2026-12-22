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
    BAM,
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

    def __init__[o: ImmOrigin](out self, row: DecodedAlignmentView[o]):
        """Copy one decoded batch row into independent storage."""
        self = Self()
        self.replace(row)

    def replace[o: ImmOrigin](mut self, row: DecodedAlignmentView[o]):
        """Retain a decoded row without re-parsing BAM."""
        self._names.clear()
        self._name = self._save(row.qname())
        self._reference = self._save(row.reference_name())
        self._mate = self._save(row.mate_reference_name())
        self._scalars = row._core()
        row.sequence().decode_into(self._bases)
        row.quality().decode_into(self._scores)
        row.cigar().decode_into(self._ops)
        self._stats = row.cigar()._stats
        self._tags.clear()
        var tags = row.tags()
        for i in range(tags._start, tags._end):
            self._tags._copy_from(tags._store[], i)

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

    def _core(self) -> _Core:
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


# Cumulative field ends. Mate may refer to this row's reference.
@fieldwise_init
struct _RowEnds(ImplicitlyCopyable):
    var core: _Core
    var stats: _CigarStats
    var name: UInt32
    var ref_end: UInt32
    var mate_start: UInt32
    var names: UInt32
    var bases: UInt32
    var scores: UInt32
    var ops: UInt32
    var tags: UInt32


struct _DecodedPool(Movable):
    var index: List[_RowEnds]
    var names: List[Byte]
    var seq: List[Byte]
    var scores: List[Byte]
    var ops: List[CigarOp]
    var tags: _TagStore

    def __init__(out self):
        self.index = List[_RowEnds]()
        self.names = List[Byte]()
        self.seq = List[Byte]()
        self.scores = List[Byte]()
        self.ops = List[CigarOp]()
        self.tags = _TagStore()

    def fits(
        self, layout: _Layout, names: Span[Byte, _], data: Span[Byte, _]
    ) -> Bool:
        # A reference name can repeat many times in a small BAM window.
        # Bound cumulative offsets even when the caller lifts the row cap.
        var n = (
            len(self.names)
            + len(layout.name.get(data))
            + len(layout.reference.get(names))
        )
        if not layout._same_reference():
            n += len(layout.mate.get(names))
        return (
            max(
                n,
                len(self.seq) + layout.length,
                len(self.scores) + len(layout.scores.get(data)),
                len(self.ops) + layout.stats.count,
                len(self.tags.entries) + len(layout.tags.get(data)) // 4,
            )
            <= 0xFFFFFFFF
        )

    def append(mut self, data: Span[Byte, _], names: Span[Byte, _], l: _Layout):
        self.names.extend(l.name.get(data))
        var name = len(self.names)
        self.names.extend(l.reference.get(names))
        var ref_end = len(self.names)
        var mate = name
        if not l._same_reference():
            mate = ref_end
            self.names.extend(l.mate.get(names))
        var s = l.sequence_view[BAM](data)
        s._write_packed(self.seq, len(self.seq))
        self.scores.extend(l.scores.get(data))
        for op in l.cigar_view[BAM](data):
            self.ops.append(op)
        var expanded = l.cigar.start > l.tags.start
        var tags = AlignmentTags(_checked=l.tags.get(data), packed=True)
        for field in tags:
            if expanded and field.name() == "CG":
                continue
            self.tags.append(field)
        self.index.append(
            _RowEnds(
                l.core,
                l.stats,
                UInt32(name),
                UInt32(ref_end),
                UInt32(mate),
                UInt32(len(self.names)),
                UInt32(len(self.seq)),
                UInt32(len(self.scores)),
                UInt32(len(self.ops)),
                UInt32(len(self.tags.entries)),
            )
        )


@fieldwise_init
struct DecodedAlignmentView[o: ImmOrigin](
    ImplicitlyCopyable, _AlignmentScalars
):
    """Read-only decoded alignment borrowing a batch field pool."""

    var _pool: Pointer[_DecodedPool, Self.o]
    var _index: Int
    comptime Name[b: ImmOrigin] = type_of(Span[Self, b]()[0].qname())
    comptime ReferenceName[b: ImmOrigin] = Self.Name[b]
    comptime Tags[b: ImmOrigin] = type_of(Span[Self, b]()[0].tags())
    comptime Sequence[b: ImmOrigin] = type_of(Span[Self, b]()[0].sequence())
    comptime Quality[b: ImmOrigin] = type_of(Span[Self, b]()[0].quality())
    comptime Cigar[b: ImmOrigin] = type_of(Span[Self, b]()[0].cigar())

    def _core(self) -> _Core:
        return self._pool[].index[self._index].core

    def qname[
        b: ImmOrigin
    ](ref[b] self) -> StringSpan[
        origin=type_of(Span(self._pool[].names)).origin
    ]:
        var start = Int(
            self._pool[].index[self._index - 1].names
        ) if self._index else 0
        return StringSpan(
            unsafe_from_utf8=Span(self._pool[].names)[
                start : Int(self._pool[].index[self._index].name)
            ]
        )

    def reference_name[
        b: ImmOrigin
    ](ref[b] self) -> StringSpan[
        origin=type_of(Span(self._pool[].names)).origin
    ]:
        ref m = self._pool[].index[self._index]
        return StringSpan(
            unsafe_from_utf8=Span(self._pool[].names)[
                Int(m.name) : Int(m.ref_end)
            ]
        )

    def mate_reference_name[
        b: ImmOrigin
    ](ref[b] self) -> StringSpan[
        origin=type_of(Span(self._pool[].names)).origin
    ]:
        ref m = self._pool[].index[self._index]
        return StringSpan(
            unsafe_from_utf8=Span(self._pool[].names)[
                Int(m.mate_start) : Int(m.names)
            ]
        )

    def sequence_length(self) -> Int:
        return Int(self._pool[].index[self._index].bases) - (
            Int(self._pool[].index[self._index - 1].bases) if self._index else 0
        )

    def sequence[
        b: ImmOrigin
    ](ref[b] self) -> AlignmentSequence[
        type_of(Span(self._pool[].seq)).origin, SAM
    ]:
        var end = Int(self._pool[].index[self._index].bases)
        var n = self.sequence_length()
        return AlignmentSequence[type_of(Span(self._pool[].seq)).origin, SAM](
            Span(self._pool[].seq)[end - n : end], n
        )

    def quality[
        b: ImmOrigin
    ](ref[b] self) -> AlignmentQuality[
        type_of(Span(self._pool[].scores)).origin, False
    ]:
        var start = Int(
            self._pool[].index[self._index - 1].scores
        ) if self._index else 0
        return AlignmentQuality[
            type_of(Span(self._pool[].scores)).origin, False
        ](
            Span(self._pool[].scores)[
                start : Int(self._pool[].index[self._index].scores)
            ]
        )

    def cigar[
        b: ImmOrigin
    ](ref[b] self) -> DecodedCigar[type_of(Span(self._pool[].ops)).origin]:
        ref m = self._pool[].index[self._index]
        return DecodedCigar(
            Span(self._pool[].ops)[Int(m.ops) - m.stats.count : Int(m.ops)],
            m.stats,
        )

    def tags[
        b: ImmOrigin
    ](ref[b] self) -> DecodedTags[origin_of(self._pool[].tags)]:
        var start = Int(
            self._pool[].index[self._index - 1].tags
        ) if self._index else 0
        return DecodedTags(
            Pointer(to=self._pool[].tags),
            start,
            Int(self._pool[].index[self._index].tags),
        )
