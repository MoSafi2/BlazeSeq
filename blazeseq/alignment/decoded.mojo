"""Reusable, independently owned logical alignment fields."""

from blazeseq.bam.record import BamView
from blazeseq.io import ByteRange
from blazeseq.sam.record import SamView

from .decoded_tags import DecodedTags, _TagStore
from .fields import (
    AlignmentQuality,
    AlignmentSequence,
    BAM,
    CigarOp,
    CigarOperations,
    SAM,
    _CigarIter,
    _CigarStats,
)
from .record import _Core, _DecodedScalars, _Layout
from .tags import AlignmentTags


@fieldwise_init
struct DecodedCigar[o: ImmOrigin](
    CigarOperations, ImplicitlyCopyable, Writable
):
    """Borrow materialized CIGAR operations in constant time."""

    comptime Iter = _CigarIter[Self.o, packed=False, decoded=True]
    """Forward iterator over decoded operations."""
    comptime Checked = Self
    comptime Cursor = Self.Iter

    var _ops: Span[CigarOp, Self.o]
    var _stats: _CigarStats

    def __getitem__(self, i: Int) raises -> CigarOp:
        """Read a zero-based operation by value."""
        if i < 0 or i >= len(self):
            raise Error("Invalid CIGAR index")
        return self._ops[i]

    def __iter__(self) -> Self.Iter:
        """Yield operations in stored order."""
        return Self.Iter(self._ops, 0)

    def checked(self) -> Self:
        return self

    def cursor(self) -> Self.Cursor:
        return self.__iter__()

    def __len__(self) -> Int:
        """Return the number of logical operations."""
        return len(self._ops)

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

    def write_repr_to(self, mut writer: Some[Writer]):
        self.write_to(writer)

    def write_to[w: Writer](self, mut writer: w):
        """Write the logical CIGAR string."""
        for op in self:
            writer.write(op)


struct DecodedAlignment(Movable, _DecodedScalars):
    """Own decoded fields, reusing storage across successful reads.

    A new owner represents an unmapped read with missing fields. Borrowed
    names, bases, scores, CIGARs and tags expire when the owner is replaced.
    """

    # Compile-time members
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

    # Fields
    var _names: List[Byte]
    var _name: ByteRange
    var _reference: ByteRange
    var _mate: ByteRange
    var _scalars: _Core
    var _bases: List[Byte]
    var _scores: List[Byte]
    var _ops: List[CigarOp]
    var _stats: _CigarStats
    var _tags: _TagStore

    # Trait implementations
    def write_to(self, mut writer: Some[Writer]):
        self._display_row(writer)

    def write_repr_to(self, mut writer: Some[Writer]):
        self.write_to(writer)

    # Lifecycle methods
    def __init__(out self):
        """Create an empty reusable alignment."""
        self._names = List[Byte]()
        self._name = ByteRange(0, 0)
        self._reference = ByteRange(0, 0)
        self._mate = ByteRange(0, 0)
        self._scalars = _Core.missing()
        self._bases = List[Byte]()
        self._scores = List[Byte]()
        self._ops = List[CigarOp]()
        self._stats = _CigarStats(0, 0, 0)
        self._tags = _TagStore()

    def __init__[
        o: ImmOrigin
    ](out self, row: SamView[o]) raises:
        """Materialize an encoded alignment into independent storage."""
        self = Self()
        self.replace(row)

    def __init__[
        o: ImmOrigin, h: ImmOrigin, r: Bool
    ](out self, row: BamView[o, h, r]) raises:
        """Materialize an encoded alignment into independent storage."""
        self = Self()
        self.replace(row)

    def __init__[o: ImmOrigin](out self, row: DecodedAlignmentView[o]):
        """Copy one decoded batch row into independent storage."""
        self = Self()
        self.replace(row)

    # Trait implementations
    def qname[
        borrow: ImmOrigin
    ](ref[borrow] self) -> StringSpan[origin=type_of(Span(self._names)).origin]:
        """Borrow the query name, empty if absent."""
        return self._name.text(Span(self._names))

    def reference_name[
        borrow: ImmOrigin
    ](
        ref[borrow] self,
    ) -> StringSpan[
        origin=type_of(Span(self._names)).origin
    ]:
        """Borrow the resolved reference name."""
        return self._reference.text(Span(self._names))

    def mate_reference_name[
        borrow: ImmOrigin
    ](
        ref[borrow] self,
    ) -> StringSpan[
        origin=type_of(Span(self._names)).origin
    ]:
        """Borrow the resolved mate reference name."""
        return self._mate.text(Span(self._names))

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

    # Public methods
    def replace[o: ImmOrigin](mut self, row: DecodedAlignmentView[o]):
        """Retain a decoded row without re-parsing BAM."""
        self._names.clear()
        self._name = _save(self._names, row.qname())
        self._reference = _save(self._names, row.reference_name())
        self._scalars = row._core()
        self._mate = (
            self._reference if self._scalars.ref_id
            == self._scalars.mate_id else _save(
                self._names, row.mate_reference_name()
            )
        )
        row.sequence().decode_into(self._bases)
        row.quality().decode_into(self._scores)
        row.cigar().decode_into(self._ops)
        self._stats = row.cigar()._stats
        self._tags.clear()
        var tags = row.tags()
        for i in range(tags._start, tags._end):
            self._tags._copy_from(tags._store[], i)

    def replace[
        o: ImmOrigin
    ](mut self, row: SamView[o]) raises:
        """Validate before replacing any field of the previous alignment."""
        row.validate()
        self._replace[SAM](row._data, row._data, row._layout)

    def replace[
        o: ImmOrigin, h: ImmOrigin, r: Bool
    ](mut self, row: BamView[o, h, r]) raises:
        """Validate before replacing any field of the previous alignment."""
        var layout = row._checked_layout()
        self._replace[BAM](row._data, row._references, layout)

    # Private helpers
    def _replace[
        e: Int
    ](
        mut self,
        data: Span[Byte, _],
        references: Span[Byte, _],
        layout: _Layout,
    ):
        self._names.clear()
        self._bases.clear()
        self._scores.clear()
        self._ops.clear()
        self._tags.clear()
        self._name, self._reference, self._mate = _append_fields[e](
            data,
            references,
            layout,
            self._names,
            self._bases,
            self._scores,
            self._ops,
            self._tags,
        )
        self._scalars = layout.core
        self._stats = layout.stats


@fieldwise_init
struct DecodedAlignmentView[o: ImmOrigin](ImplicitlyCopyable, _DecodedScalars):
    """Read-only decoded alignment borrowing a batch field pool."""

    # Compile-time members
    comptime Name[b: ImmOrigin] = type_of(Span[Self, b]()[0].qname())
    comptime ReferenceName[b: ImmOrigin] = Self.Name[b]
    comptime Tags[b: ImmOrigin] = type_of(Span[Self, b]()[0].tags())
    comptime Sequence[b: ImmOrigin] = type_of(Span[Self, b]()[0].sequence())
    comptime Quality[b: ImmOrigin] = type_of(Span[Self, b]()[0].quality())
    comptime Cigar[b: ImmOrigin] = type_of(Span[Self, b]()[0].cigar())

    # Fields
    var _pool: Pointer[_DecodedPool, Self.o]
    var _index: Int

    # Trait implementations
    def write_to(self, mut writer: Some[Writer]):
        self._display_row(writer)

    def write_repr_to(self, mut writer: Some[Writer]):
        self.write_to(writer)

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
        var end = Int(self._pool[].index[self._index].name)
        return ByteRange(start, end).text(Span(self._pool[].names))

    def reference_name[
        b: ImmOrigin
    ](ref[b] self) -> StringSpan[
        origin=type_of(Span(self._pool[].names)).origin
    ]:
        ref m = self._pool[].index[self._index]
        return ByteRange(Int(m.name), Int(m.ref_end)).text(
            Span(self._pool[].names)
        )

    def mate_reference_name[
        b: ImmOrigin
    ](ref[b] self) -> StringSpan[
        origin=type_of(Span(self._pool[].names)).origin
    ]:
        ref m = self._pool[].index[self._index]
        return ByteRange(Int(m.mate_start), Int(m.names)).text(
            Span(self._pool[].names)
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
        var start = Int(
            self._pool[].index[self._index - 1].ops
        ) if self._index else 0
        return DecodedCigar(
            Span(self._pool[].ops)[start : Int(m.ops)],
            _CigarStats(Int(m.ops) - start, m.query, m.span),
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


# Cumulative field ends. Mate may refer to this row's reference.
@fieldwise_init
struct _RowEnds(ImplicitlyCopyable):
    var core: _Core
    var query: Int
    var span: Int
    var name: UInt32
    var ref_end: UInt32
    var mate_start: UInt32
    var names: UInt32
    var bases: UInt32
    var scores: UInt32
    var ops: UInt32
    var tags: UInt32


struct _DecodedPool(Movable):
    # Cumulative row end, assigned when the batch takes this pool.
    var end: Int
    var index: List[_RowEnds]
    var names: List[Byte]
    var seq: List[Byte]
    var scores: List[Byte]
    var ops: List[CigarOp]
    var tags: _TagStore

    def __init__(out self):
        self.end = 0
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
                len(self.seq) + layout.sequence_length[BAM](),
                len(self.scores) + len(layout.scores.get(data)),
                len(self.ops) + layout.stats.count,
                len(self.tags.entries) + len(data[layout.tags_start :]) // 4,
            )
            <= 0xFFFFFFFF
        )

    def append(mut self, data: Span[Byte, _], names: Span[Byte, _], l: _Layout):
        var name, reference, mate = _append_fields[BAM](
            data,
            names,
            l,
            self.names,
            self.seq,
            self.scores,
            self.ops,
            self.tags,
        )
        self.index.append(
            _RowEnds(
                l.core,
                l.stats.query,
                l.stats.span,
                UInt32(name.end),
                UInt32(reference.end),
                UInt32(mate.start),
                UInt32(len(self.names)),
                UInt32(len(self.seq)),
                UInt32(len(self.scores)),
                UInt32(len(self.ops)),
                UInt32(len(self.tags.entries)),
            )
        )


def _save(mut names: List[Byte], name: StringSpan) -> ByteRange:
    var start = len(names)
    names.extend(name.as_bytes())
    return ByteRange(start, len(names))


@inline(.always)
def _append_fields[
    e: Int
](
    data: Span[Byte, _],
    references: Span[Byte, _],
    layout: _Layout,
    mut names: List[Byte],
    mut bases: List[Byte],
    mut scores: List[Byte],
    mut ops: List[CigarOp],
    mut store: _TagStore,
) -> Tuple[ByteRange, ByteRange, ByteRange]:
    var name = _save(names, layout.name.text(data))
    var reference = _save(names, layout.reference.text(references))
    var mate = reference if layout._same_reference() else _save(
        names, layout.mate.text(references)
    )
    # SAM is only materialized into a single owner. BAM can also append
    # directly to a batch without clearing any preceding row.
    comptime if e == SAM:
        layout.sequence_view[e](data).decode_into(bases)
        layout.quality_view[e](data).decode_into(scores)
    else:
        layout.sequence_view[e](data)._write_packed(bases, len(bases))
        scores.extend(layout.scores.get(data))
    for op in layout.cigar_view[e](data):
        ops.append(op)

    # Suppress the physical CG only when it supplied the logical CIGAR.
    comptime packed = e != SAM
    var expanded = packed and layout.cigar.start > layout.tags_start
    var tags = AlignmentTags(_checked=data[layout.tags_start :], packed=packed)
    for field in tags:
        if expanded and field.name() == "CG":
            continue
        store.append(field)
    return name, reference, mate
