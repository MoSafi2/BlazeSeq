"""Shared alignment operations and storage. Positions are zero based."""

from .fields import (
    AlignmentBytes,
    AlignmentSequence,
    AlignmentCigar,
    AlignmentQuality,
    SAM,
    OWNED,
)


@fieldwise_init
struct AlignmentFlags(ImplicitlyCopyable):
    """SAM bit mask. Mapping state is independent of whether POS is present."""

    var bits: UInt16

    def is_paired(self) -> Bool:
        return (self.bits & 1) != 0

    def is_unmapped(self) -> Bool:
        return (self.bits & 4) != 0

    def is_reverse(self) -> Bool:
        return (self.bits & 16) != 0

    def is_secondary(self) -> Bool:
        return (self.bits & 256) != 0

    def is_duplicate(self) -> Bool:
        return (self.bits & 1024) != 0

    def is_supplementary(self) -> Bool:
        return (self.bits & 2048) != 0

    def is_primary(self) -> Bool:
        return not (self.is_secondary() or self.is_supplementary())


trait Alignment:
    """Common operations for borrowed rows and views of retained records."""

    comptime Sequence: AlignmentBytes
    comptime Quality: AlignmentBytes
    comptime Cigar: Writable & Deinitable

    def sequence(self) -> Self.Sequence:
        ...

    def quality(self) -> Self.Quality:
        ...

    def cigar(self) -> Self.Cigar:
        ...

    def flags(self) -> AlignmentFlags:
        ...

    def position(self) -> Optional[Int]:
        ...

    def mapping_quality(self) -> Optional[Byte]:
        ...

    def mate_position(self) -> Optional[Int]:
        ...

    def template_length(self) -> Int:
        ...

    def sequence_length(self) -> Int:
        ...


@fieldwise_init
struct _Slice(ImplicitlyCopyable):
    var start: Int
    var end: Int

    def get[o: ImmOrigin](self, data: Span[Byte, o]) -> Span[Byte, o]:
        return data[self.start : self.end]


@fieldwise_init
struct _Layout(ImplicitlyCopyable):
    # Reference offsets address the name dictionary for borrowed BAM rows.
    # Other offsets are relative to the record, never to its input buffer.
    var name: _Slice
    var reference: _Slice
    var cigar: _Slice
    var mate: _Slice
    var bases: _Slice
    var scores: _Slice
    var tags: _Slice
    var flags: AlignmentFlags
    var pos: Int
    var mapq: Byte
    var mate_pos: Int
    var tlen: Int
    var length: Int
    var packed: Bool


def _position(value: Int) -> Optional[Int]:
    if value < 0:
        return None
    return value


def _mapq(value: Byte) -> Optional[Byte]:
    if value == 255:
        return None
    return value


@fieldwise_init
struct AlignmentView[o: ImmOrigin, h: ImmOrigin = o, encoding: Int = SAM](
    Alignment, ImplicitlyCopyable
):
    """Immutable borrowed alignment. Retain it with to_record() before advancing.

    Missing fields use empty spans. Use phred() for a numeric score.
    """

    comptime Sequence = AlignmentSequence[Self.o, Self.encoding]
    comptime Quality = AlignmentQuality[Self.o]
    comptime Cigar = AlignmentCigar[Self.o]

    var _data: Span[Byte, Self.o]
    var _layout: _Layout
    var _references: Span[Byte, Self.h]

    def qname(self) -> StringSpan[origin=Self.o]:
        return StringSpan(unsafe_from_utf8=self._layout.name.get(self._data))

    def reference_name(self) -> StringSpan[origin=Self.h]:
        return StringSpan(
            unsafe_from_utf8=self._layout.reference.get(self._references)
        )

    def mate_reference_name(self) -> StringSpan[origin=Self.h]:
        return StringSpan(
            unsafe_from_utf8=self._layout.mate.get(self._references)
        )

    def sequence(self) -> AlignmentSequence[Self.o, Self.encoding]:
        return AlignmentSequence[Self.o, Self.encoding](
            self._layout.bases.get(self._data),
            self._layout.length,
            self._layout.packed,
        )

    def sequence_length(self) -> Int:
        return self._layout.length

    def quality(self) -> AlignmentQuality[Self.o]:
        return AlignmentQuality(
            self._layout.scores.get(self._data),
            Byte(0 if self._layout.packed else 33),
        )

    def phred(self, index: Int) raises -> Byte:
        return self.quality()[index]

    def cigar(self) -> AlignmentCigar[Self.o]:
        return AlignmentCigar(
            self._layout.cigar.get(self._data), self._layout.packed
        )

    def is_bam(self) -> Bool:
        return self._layout.packed

    def raw_tags(self) -> Span[Byte, Self.o]:
        """Native BAM auxiliary bytes or tab-delimited SAM tags."""
        return self._layout.tags.get(self._data)

    def flags(self) -> AlignmentFlags:
        return self._layout.flags

    def position(self) -> Optional[Int]:
        return _position(self._layout.pos)

    def mate_position(self) -> Optional[Int]:
        return _position(self._layout.mate_pos)

    def mapping_quality(self) -> Optional[Byte]:
        return _mapq(self._layout.mapq)

    def template_length(self) -> Int:
        return self._layout.tlen

    def to_record(self) -> AlignmentRecord:
        var record = AlignmentRecord()
        record._replace(self)
        return record^


struct AlignmentRecord(Movable):
    """A reusable owner of one alignment. A new record is initially empty."""

    var _data: List[Byte]
    var _layout: Optional[_Layout]

    def __init__(out self):
        self._data = List[Byte]()
        self._layout = None

    def _replace[
        o: ImmOrigin, h: ImmOrigin, e: Int
    ](mut self, ref row: AlignmentView[o, h, e]):
        self._data.clear()
        self._data.extend(row._data)
        var layout = row._layout
        if layout.packed:
            # The reader's header can disappear while this owner is retained.
            var start = len(self._data)
            self._data.extend(layout.reference.get(row._references))
            layout.reference = _Slice(start, len(self._data))
            start = len(self._data)
            self._data.extend(layout.mate.get(row._references))
            layout.mate = _Slice(start, len(self._data))
        self._layout = layout

    def view(
        self,
    ) raises -> AlignmentView[type_of(Span(self._data)).origin, encoding=OWNED]:
        if not self._layout:
            raise Error("Empty alignment record")
        return AlignmentView[type_of(Span(self._data)).origin, encoding=OWNED](
            Span(self._data), self._layout.value(), Span(self._data)
        )
