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
from .record import _Core, _ParsedScalars, _Layout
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


struct DecodedAlignment(Movable, _ParsedScalars):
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
    comptime Tags[borrow: ImmOrigin] = type_of(Span[Self, borrow]()[0].tags())
    """Logical tag collection."""

    # Fields
    var _fields: _DecodedFields
    var _name: ByteRange
    var _reference: ByteRange
    var _mate: ByteRange
    var _scalars: _Core
    var _stats: _CigarStats

    # Trait implementations
    def write_to(self, mut writer: Some[Writer]):
        self._display_row(writer)

    def write_repr_to(self, mut writer: Some[Writer]):
        self.write_to(writer)

    # Lifecycle methods
    def __init__(out self):
        """Create an empty reusable alignment."""
        self._fields = _DecodedFields()
        self._name = ByteRange(0, 0)
        self._reference = ByteRange(0, 0)
        self._mate = ByteRange(0, 0)
        self._scalars = _Core.missing()
        self._stats = _CigarStats(0, 0, 0)

    def __init__[o: ImmOrigin](out self, row: SamView[o]) raises:
        """Materialize an encoded alignment into independent storage."""
        self = Self()
        self.replace(row)

    def __init__[
        o: ImmOrigin, h: ImmOrigin
    ](out self, row: BamView[o, h]) raises:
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
    ](ref[borrow] self) -> StringSpan[
        origin=type_of(Span(self._fields.names)).origin
    ]:
        """Borrow the query name, empty if absent."""
        return self._name.text(Span(self._fields.names))

    def reference_name[
        borrow: ImmOrigin
    ](
        ref[borrow] self,
    ) -> StringSpan[
        origin=type_of(Span(self._fields.names)).origin
    ]:
        """Borrow the resolved reference name."""
        return self._reference.text(Span(self._fields.names))

    def mate_reference_name[
        borrow: ImmOrigin
    ](
        ref[borrow] self,
    ) -> StringSpan[
        origin=type_of(Span(self._fields.names)).origin
    ]:
        """Borrow the resolved mate reference name."""
        return self._mate.text(Span(self._fields.names))

    def _core(self) -> _Core:
        return self._scalars

    def sequence[
        borrow: ImmOrigin
    ](
        ref[borrow] self,
    ) -> AlignmentSequence[
        type_of(Span(self._fields.bases)).origin, SAM
    ]:
        """Borrow ASCII bases in stored orientation."""
        return Self.Sequence[borrow](
            Span(self._fields.bases), len(self._fields.bases)
        )

    def quality[
        borrow: ImmOrigin
    ](ref[borrow] self) -> AlignmentQuality[
        type_of(Span(self._fields.scores)).origin, phred33=False
    ]:
        """Borrow numeric Phred scores, empty when absent."""
        return Self.Quality[borrow](Span(self._fields.scores))

    def cigar[
        borrow: ImmOrigin
    ](ref[borrow] self) -> DecodedCigar[type_of(Span(self._fields.ops)).origin]:
        """Borrow logical operations including expanded long CIGARs."""
        return DecodedCigar(Span(self._fields.ops), self._stats)

    def tags[
        borrow: ImmOrigin
    ](ref[borrow] self) -> DecodedTags[origin_of(self._fields.tags)]:
        """Borrow ordered logical auxiliary fields."""
        return DecodedTags(Pointer(to=self._fields.tags))

    # Public methods
    def replace[o: ImmOrigin](mut self, row: DecodedAlignmentView[o]):
        """Retain a decoded row without re-parsing BAM."""
        ref fields = self._fields
        fields.names.clear()
        self._name = _save(fields.names, row.qname())
        self._reference = _save(fields.names, row.reference_name())
        self._scalars = row._core()
        self._mate = (
            self._reference if self._scalars.ref_id
            == self._scalars.mate_id else _save(
                fields.names, row.mate_reference_name()
            )
        )
        row.sequence().decode_into(fields.bases)
        row.quality().decode_into(fields.scores)
        var cigar = row.cigar()
        cigar.decode_into(fields.ops)
        self._stats = cigar._stats
        fields.tags.clear()
        var tags = row.tags()
        for i in range(tags._start, tags._end):
            fields.tags._copy_from(tags._store[], i)

    def replace[o: ImmOrigin](mut self, row: SamView[o]) raises:
        """Validate before replacing any field of the previous alignment."""
        row.validate()
        row._decode_into(self, row._layout)

    def replace[
        o: ImmOrigin, h: ImmOrigin
    ](mut self, row: BamView[o, h]) raises:
        """Validate before replacing any field of the previous alignment."""
        row._decode_into(self, row._checked_layout())

    # Private helpers
    def _replace[
        e: Int
    ](
        mut self,
        data: Span[Byte, _],
        references: Span[Byte, _],
        layout: _Layout,
    ):
        self._fields.clear()
        self._name, self._reference, self._mate = self._fields.append[e](
            data, references, layout
        )
        self._scalars = layout.core
        self._stats = layout.stats


@fieldwise_init
struct DecodedAlignmentView[o: ImmOrigin](ImplicitlyCopyable, _ParsedScalars):
    """Read-only decoded alignment borrowing a batch field pool."""

    # Compile-time members
    comptime Name[b: ImmOrigin] = type_of(Span[Self, b]()[0].qname())
    comptime Tags[b: ImmOrigin] = type_of(Span[Self, b]()[0].tags())
    comptime Sequence[b: ImmOrigin] = type_of(Span[Self, b]()[0].sequence())
    comptime Quality[b: ImmOrigin] = type_of(Span[Self, b]()[0].quality())
    comptime Cigar[b: ImmOrigin] = type_of(Span[Self, b]()[0].cigar())

    # Fields
    var _pool: Pointer[_DecodedPool, Self.o]
    var _index: Int  # One-based in the pool, after the zero entry.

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
        origin=type_of(Span(self._pool[].fields.names)).origin
    ]:
        ref pool = self._pool[]
        var start = Int(pool.index[self._index - 1].names)
        var end = Int(pool.index[self._index].name)
        return ByteRange(start, end).text(Span(pool.fields.names))

    def reference_name[
        b: ImmOrigin
    ](ref[b] self) -> StringSpan[
        origin=type_of(Span(self._pool[].fields.names)).origin
    ]:
        ref m = self._pool[].index[self._index]
        return ByteRange(Int(m.name), Int(m.ref_end)).text(
            Span(self._pool[].fields.names)
        )

    def mate_reference_name[
        b: ImmOrigin
    ](ref[b] self) -> StringSpan[
        origin=type_of(Span(self._pool[].fields.names)).origin
    ]:
        ref m = self._pool[].index[self._index]
        return ByteRange(Int(m.mate_start), Int(m.names)).text(
            Span(self._pool[].fields.names)
        )

    def sequence[
        b: ImmOrigin
    ](ref[b] self) -> AlignmentSequence[
        type_of(Span(self._pool[].fields.bases)).origin, SAM
    ]:
        ref pool = self._pool[]
        var start = Int(pool.index[self._index - 1].bases)
        var end = Int(pool.index[self._index].bases)
        return Self.Sequence[b](Span(pool.fields.bases)[start:end], end - start)

    def quality[
        b: ImmOrigin
    ](ref[b] self) -> AlignmentQuality[
        type_of(Span(self._pool[].fields.scores)).origin, False
    ]:
        ref pool = self._pool[]
        var start = Int(pool.index[self._index - 1].scores)
        var end = Int(pool.index[self._index].scores)
        return Self.Quality[b](Span(pool.fields.scores)[start:end])

    def cigar[
        b: ImmOrigin
    ](ref[b] self) -> DecodedCigar[
        type_of(Span(self._pool[].fields.ops)).origin
    ]:
        ref pool = self._pool[]
        ref m = pool.index[self._index]
        var start = Int(pool.index[self._index - 1].ops)
        return DecodedCigar(
            Span(pool.fields.ops)[start : Int(m.ops)],
            _CigarStats(Int(m.ops) - start, m.query, m.span),
        )

    def tags[
        b: ImmOrigin
    ](ref[b] self) -> DecodedTags[origin_of(self._pool[].fields.tags)]:
        ref pool = self._pool[]
        var start = Int(pool.index[self._index - 1].tags)
        var end = Int(pool.index[self._index].tags)
        return DecodedTags(Pointer(to=pool.fields.tags), start, end)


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


struct _DecodedPool(Movable, Sized):
    # Cumulative row end, assigned when the batch takes this pool.
    var end: Int
    var index: List[_RowEnds]
    var fields: _DecodedFields

    def __init__(out self):
        self.end = 0
        # Entry zero supplies the start offsets for the first row.
        self.index = List[_RowEnds]()
        self.index.append(
            _RowEnds(_Core.missing(), 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)
        )
        self.fields = _DecodedFields()

    def __len__(self) -> Int:
        return len(self.index) - 1

    def fits(
        self, layout: _Layout, names: Span[Byte, _], data: Span[Byte, _]
    ) -> Bool:
        # A reference name can repeat many times in a small BAM window.
        # Bound cumulative offsets even when the caller lifts the row cap.
        var n = (
            len(self.fields.names)
            + len(layout.name.get(data))
            + len(layout.reference.get(names))
        )
        if not layout._same_reference():
            n += len(layout.mate.get(names))
        return (
            max(
                n,
                len(self.fields.bases) + layout.sequence_length[BAM](),
                len(self.fields.scores) + len(layout.scores.get(data)),
                len(self.fields.ops) + layout.stats.count,
                len(self.fields.tags.entries)
                + len(data[layout.tags_start :]) // 4,
            )
            <= 0xFFFFFFFF
        )

    def append(mut self, data: Span[Byte, _], names: Span[Byte, _], l: _Layout):
        var name, reference, mate = self.fields.append[BAM](data, names, l)
        self.index.append(
            _RowEnds(
                l.core,
                l.stats.query,
                l.stats.span,
                UInt32(name.end),
                UInt32(reference.end),
                UInt32(mate.start),
                UInt32(len(self.fields.names)),
                UInt32(len(self.fields.bases)),
                UInt32(len(self.fields.scores)),
                UInt32(len(self.fields.ops)),
                UInt32(len(self.fields.tags.entries)),
            )
        )


def _save(mut names: List[Byte], name: StringSpan) -> ByteRange:
    var start = len(names)
    names.extend(name.as_bytes())
    return ByteRange(start, len(names))


struct _DecodedFields(Movable):
    """Reusable field buffers for a decoded owner or a group of rows."""

    var names: List[Byte]
    var bases: List[Byte]
    var scores: List[Byte]
    var ops: List[CigarOp]
    var tags: _TagStore

    def __init__(out self):
        self.names = List[Byte]()
        self.bases = List[Byte]()
        self.scores = List[Byte]()
        self.ops = List[CigarOp]()
        self.tags = _TagStore()

    def clear(mut self):
        self.names.clear()
        self.bases.clear()
        self.scores.clear()
        self.ops.clear()
        self.tags.clear()

    @inline(.always)
    def append[
        e: Int
    ](
        mut self,
        data: Span[Byte, _],
        references: Span[Byte, _],
        layout: _Layout,
    ) -> Tuple[ByteRange, ByteRange, ByteRange]:
        var name = _save(self.names, layout.name.text(data))
        var reference = _save(self.names, layout.reference.text(references))
        var mate = reference if layout._same_reference() else _save(
            self.names, layout.mate.text(references)
        )
        # SAM is only materialized into a single owner. BAM can also append
        # directly to a batch without clearing any preceding row.
        comptime if e == SAM:
            layout.sequence_view[e](data).decode_into(self.bases)
            layout.quality_view[e](data).decode_into(self.scores)
        else:
            layout.sequence_view[e](data)._write_packed(
                self.bases, len(self.bases)
            )
            self.scores.extend(layout.scores.get(data))
        for op in layout.cigar_view[e](data):
            self.ops.append(op)

        # Suppress the physical CG only when it supplied the logical CIGAR.
        comptime packed = e != SAM
        var expanded = packed and layout.cigar.start > layout.tags_start
        var tags = AlignmentTags(
            _checked=data[layout.tags_start :], packed=packed
        )
        for field in tags:
            if expanded and field.name() == "CG":
                continue
            self.tags.append(field)
        return name, reference, mate
