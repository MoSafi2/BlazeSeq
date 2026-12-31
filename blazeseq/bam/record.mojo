"""Borrowed and owned BAM records."""

from blazeseq.errors import ParseError
from blazeseq.alignment.decoded import DecodedAlignment, _DecodedPool
from blazeseq.alignment.fields import (
    AlignmentSequence,
    BAM,
)
from blazeseq.alignment.reader import _EncodedRecord, _ReaderRow
from blazeseq.alignment.record import (
    Alignment,
    AlignmentFlags,
    _Core,
    _Layout,
    _position,
)
from blazeseq.alignment.tags import AlignmentTags
from blazeseq.bam.decode import _BamBounds, _check_id, _check_position
from blazeseq.bam.fields import _BamCigar, _BamQuality
from .batch import BamBatch
from blazeseq.io import ByteRange


trait _BamScalars(Alignment):
    """BAM coordinates and dictionary IDs are checked on access."""

    def _core(self) -> _Core:
        ...

    def _ref_range(self, mate: Bool) -> ByteRange:
        ...

    def _checked_reference(self, mate: Bool) raises -> Tuple[Int, ByteRange]:
        var core = self._core()
        var id = core.mate_id if mate else core.ref_id
        var name = self._ref_range(mate)
        _check_id(id, name)
        return id, name

    def flags(self) -> AlignmentFlags:
        """Read the SAM flag bits from the BAM core."""
        return self._core().flags

    def mapping_quality(self) -> Optional[Byte]:
        """Return MAPQ or None for the unavailable value 255."""
        return self._core().mapping_quality()

    def template_length(self) -> Int:
        """Return the signed template length in bases."""
        return Int(self._core().tlen)

    def reference_id(self) raises -> Optional[Int]:
        """Return the zero-based header index of the reference, or None if
        missing.
        """
        var id, _ = self._checked_reference(False)
        return _position(id)

    def mate_reference_id(self) raises -> Optional[Int]:
        """Return the zero-based header index of the mate reference, or None
        if missing.
        """
        var id, _ = self._checked_reference(True)
        return _position(id)

    def start(self) raises -> Optional[Int]:
        """Return the zero-based alignment start, or None if missing."""
        var pos = Int(self._core().pos)
        _check_position(pos)
        return _position(pos)

    def mate_start(self) raises -> Optional[Int]:
        """Return the mate’s zero-based alignment start, or None if missing."""
        var pos = Int(self._core().mate_pos)
        _check_position(pos)
        return _position(pos)


@fieldwise_init
struct BamView[
    o: ImmOrigin,
    h: ImmOrigin = o,
](_BamScalars, _ReaderRow):
    """Immutable borrowed alignment. Retain it with to_record() before advancing.

    Indexing checks the selected score or operation. Ordinary iteration
    checks the whole field first. Use cursor() for incremental checks or
    checked() to reuse a validated field. Use validate() for the entire row.

    Copying preserves the encoding and any deferred checks.
    """

    comptime Record = BamRecord
    """Owned record type for retaining this row."""
    comptime Name[borrow: ImmOrigin] = StringSpan[origin=Self.o]
    """Query name borrowed from record bytes."""
    comptime ReferenceName[borrow: ImmOrigin] = StringSpan[origin=Self.h]
    """Reference names borrowed from the dictionary."""
    comptime Tags[borrow: ImmOrigin] = AlignmentTags[Self.o]
    """Encoded auxiliary fields."""
    comptime Sequence[borrow: ImmOrigin] = AlignmentSequence[Self.o, BAM]
    """Borrowed sequence type."""
    comptime Quality[borrow: ImmOrigin] = _BamQuality[Self.o]
    """Quality field representation for this encoding."""
    comptime Cigar[borrow: ImmOrigin] = _BamCigar[Self.o]
    """Operation representation for this encoding."""
    var _data: Span[Byte, Self.o]
    var _layout: _BamBounds
    var _reference: ByteRange
    var _mate: ByteRange
    var _references: Span[Byte, Self.h]

    # Trait implementations
    def write_to(self, mut writer: Some[Writer]):
        """Format one alignment for display. Use SamWriter or BamWriter for
        file output.
        """
        self._display_row(writer)

    def write_repr_to(self, mut writer: Some[Writer]):
        """Use the same alignment display format as write_to()."""
        self.write_to(writer)

    # Lifecycle methods
    @inline(.always)
    def __init__(
        out self,
        data: Span[Byte, Self.o],
        bounds: _BamBounds,
        locations: Span[ByteRange, Self.h],
        names: Span[Byte, Self.h],
    ):
        """Borrow a BAM body with known field bounds and a reference
        dictionary for resolving names.
        """
        self._data = data
        self._layout = bounds
        self._references = names
        # Invalid IDs keep an empty range until a checked access.
        var core = bounds.core(data)
        self._reference = _lookup(locations, core.ref_id)
        self._mate = _lookup(locations, core.mate_id)

    @implicit
    def __init__[
        src: ImmOrigin
    ](
        out self: BamView[BamRecord._DataOrigin[src]],
        ref[src] record: BamRecord,
    ):
        """Borrow fields from an owned record for its lifetime without
        copying.
        """
        self = record.view()

    # Trait implementations
    @inline(.always)
    def _core(self) -> _Core:
        return self._layout.core(self._data)

    def _ref_range(self, mate: Bool) -> ByteRange:
        return self._mate if mate else self._reference

    def qname[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> StringSpan[origin=Self.o]:
        """Borrow the checked query name, empty for an unavailable name."""
        return self._layout.name(self._data).text(self._data)

    def reference_name[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> Self.ReferenceName[borrow]:
        """Borrow the resolved reference name. An empty name means the reference
        is absent.
        """
        var _, name = self._checked_reference(False)
        return name.text(self._references)

    def mate_reference_name[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> Self.ReferenceName[borrow]:
        """Borrow the mate name resolved from its dictionary ID. A mate on the
        same reference yields that reference’s name.
        """
        var _, name = self._checked_reference(True)
        return name.text(self._references)

    def sequence[borrow: ImmOrigin](ref[borrow] self) -> Self.Sequence[borrow]:
        """Borrow bases in stored orientation, indexed as ASCII bytes."""
        return self._layout.sequence(self._data)

    def quality[borrow: ImmOrigin](ref[borrow] self) -> Self.Quality[borrow]:
        """Borrow scores. BAM checks individual scores on indexing and all on iteration.
        """
        return self._layout.quality(self._data)

    def cigar[borrow: ImmOrigin](ref[borrow] self) raises -> Self.Cigar[borrow]:
        """Resolve CG if necessary. BAM operations are checked on use."""
        return self._layout.cigar_view(self._data)

    def _expanded_cigar(self) -> Bool:
        return self._layout._placeholder(self._data)

    def tags[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> AlignmentTags[Self.o]:
        """Check the complete tag section before exposing any typed field.

        Retain the returned collection for repeated lookups on a deferred row.
        """
        return self._layout.tags(self._data)

    def _store(self, mut record: Self.Record):
        record.replace(self)

    comptime _Native = BamBatch

    def _append_encoded(self, mut batch: Self._Native) raises ParseError -> Int:
        batch._append(self)
        return len(self._data)

    def _append_decoded(
        self, mut pool: _DecodedPool, layout: _Layout
    ) raises ParseError -> Int:
        if not pool.fits[BAM](layout, self._references, self._data):
            raise ParseError("Decoded row exceeds field pool capacity")
        pool.append[BAM](self._data, self._references, layout)
        pool.end += 1
        return len(self._data)

    def _decode_into(self, mut record: DecodedAlignment, layout: _Layout):
        record._replace[BAM](self._data, self._references, layout)

    def to_record(self) -> BamRecord:
        """Copy the encoded body and referenced names before advancing. Call
        `validate()` separately for deferred checks.
        """
        return BamRecord(self)

    # Public methods
    def validate(self) raises:
        """Finish all deferred checks without copying or decoding the row."""
        _ = self._checked_layout()

    def _append_native_tags(self, mut dst: List[Byte], binary: Bool) -> Bool:
        if not binary or self._expanded_cigar():
            return False
        dst.extend(self.raw_tags())
        return True

    def raw_tags(self) -> Span[Byte, Self.o]:
        """Native auxiliary bytes. This intentionally skips deferred checks."""
        return self._data[Int(self._layout.aux) :]

    # Private helpers
    @inline(.always)
    def _checked_layout(self) raises -> _Layout:
        return self._layout.checked(
            self._data,
            self._core(),
            self._reference,
            self._mate,
        )


struct BamRecord(_BamScalars, _EncodedRecord):
    """Own the encoded BAM body and reference names independently of the reader. A
    retained row can still have malformed fields. Call `validate()` to finish
    checking it, or use `next_decoded()` on the reader for editable fields.
    """

    comptime _DataOrigin[borrow: ImmOrigin] = origin_of(
        Span[Self, borrow]()[0]._data[0]
    )
    comptime Name[borrow: ImmOrigin] = StringSpan[
        origin=Self._DataOrigin[borrow]
    ]
    """Query name borrowed from record bytes."""
    comptime Tags[borrow: ImmOrigin] = AlignmentTags[Self._DataOrigin[borrow]]
    """Encoded auxiliary fields."""
    comptime Sequence[borrow: ImmOrigin] = AlignmentSequence[
        Self._DataOrigin[borrow], BAM
    ]
    """Borrowed sequence type."""
    comptime Quality[borrow: ImmOrigin] = _BamQuality[Self._DataOrigin[borrow]]
    """Borrowed quality type."""
    comptime Cigar[borrow: ImmOrigin] = _BamCigar[Self._DataOrigin[borrow]]
    """Borrowed CIGAR type."""

    # Fields
    var _data: List[Byte]
    var _layout: _BamBounds
    # RNAME follows the body. A distinct RNEXT occupies the tail.
    var _reference: ByteRange

    # Trait implementations
    def write_to(self, mut writer: Some[Writer]):
        """Format one alignment for display. Use SamWriter or BamWriter for
        file output.
        """
        self._display_row(writer)

    def write_repr_to(self, mut writer: Some[Writer]):
        """Use the same alignment display format as write_to()."""
        self.write_to(writer)

    # Lifecycle methods
    def __init__(out self):
        """Create an unmapped record with missing fields."""
        var data = List[Byte](length=34, fill=0)
        for j in range(8):
            data[j] = 255
            data[20 + j] = 255
        data[8] = 2
        data[9] = 255
        data[14] = 4
        data[32] = 42
        self._data = data^
        self._layout = _BamBounds(34, 34, 34, 34)
        self._reference = ByteRange(34, 34)

    def __init__[o: ImmOrigin, h: ImmOrigin](out self, row: BamView[o, h]):
        """Copy a view into an owned encoded record that survives the next
        read.
        """
        self._data = List[Byte]()
        self._layout = row._layout
        self._reference = _copy_bam(self._data, row)

    # Trait implementations
    def _core(self) -> _Core:
        return self._layout.core(Span(self._data))

    def _ref_range(self, mate: Bool) -> ByteRange:
        var core = self._core()
        if mate and core.ref_id != core.mate_id:
            return ByteRange(self._reference.end, len(self._data))
        return self._reference

    def qname[borrow: ImmOrigin](ref[borrow] self) raises -> Self.Name[borrow]:
        """Borrow the query name, empty for an unavailable name."""
        var data = self._body()
        return self._layout.name(data).text(data)

    def reference_name[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> Self.ReferenceName[borrow]:
        """Borrow the resolved reference name. An empty name means the reference
        is absent.
        """
        var _, name = self._checked_reference(False)
        return name.text(Span(self._data))

    def mate_reference_name[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> Self.ReferenceName[borrow]:
        """Borrow the mate name resolved from its dictionary ID. A mate on the
        same reference yields that reference’s name.
        """
        var _, name = self._checked_reference(True)
        return name.text(Span(self._data))

    def sequence[borrow: ImmOrigin](ref[borrow] self) -> Self.Sequence[borrow]:
        """Borrow bases in stored orientation, indexed as ASCII bytes."""
        return self._layout.sequence(self._body())

    def quality[borrow: ImmOrigin](ref[borrow] self) -> Self.Quality[borrow]:
        """Borrow numeric Phred scores, empty when missing."""
        return self._layout.quality(self._body())

    def cigar[borrow: ImmOrigin](ref[borrow] self) raises -> Self.Cigar[borrow]:
        """Borrow logical operations in alignment order. Use `checked()` for
        whole-field validation before repeated access.
        """
        return self._layout.cigar_view(self._body())

    def _expanded_cigar(self) -> Bool:
        return self._layout._placeholder(self._body())

    def tags[borrow: ImmOrigin](ref[borrow] self) raises -> Self.Tags[borrow]:
        """Borrow checked tags. Reuse this collection for multiple lookups."""
        return self._layout.tags(self._body())

    # Public methods
    def replace[o: ImmOrigin, h: ImmOrigin](mut self, row: BamView[o, h]):
        """Replace the record while reusing its allocation."""
        self._data.clear()
        self._layout = row._layout
        self._reference = _copy_bam(self._data, row)

    def view[
        borrow: ImmOrigin
    ](ref[borrow] self) -> BamView[Self._DataOrigin[borrow]]:
        """Borrow this record until it is replaced."""
        return BamView[Self._DataOrigin[borrow]](
            self._body(),
            self._layout,
            self._reference,
            self._ref_range(True),
            Span(self._data),
        )

    def validate(self) raises:
        """Finish any deferred checks on the retained encoded bytes."""
        _ = self._layout.checked(
            self._body(), self._core(), self._reference, self._ref_range(True)
        )

    def _append_native_tags(self, mut dst: List[Byte], binary: Bool) -> Bool:
        if not binary or self._expanded_cigar():
            return False
        dst.extend(self.raw_tags())
        return True

    def raw_tags(self) -> Span[Byte, origin_of(self._data[0])]:
        """Native auxiliary bytes. This intentionally skips deferred checks."""
        return self._body()[Int(self._layout.aux) :]

    def _body(self) -> Span[Byte, origin_of(self._data[0])]:
        # Retained names follow the auxiliary fields in the same allocation.
        return Span(self._data)[: self._reference.start]


@inline(.always)
def _lookup(locations: Span[ByteRange, _], id: Int) -> ByteRange:
    if id < 0 or id >= len(locations):
        return ByteRange(0, 0)
    return locations[id]


@inline(.always)
def _copy_bam[
    o: ImmOrigin, h: ImmOrigin
](mut dst: List[Byte], row: BamView[o, h]) -> ByteRange:
    """Append the body followed by RNAME and a distinct RNEXT."""
    var names = row._references
    var reference = row._reference.get(names)
    var core = row._core()
    var mate = names[:0]
    if core.ref_id != core.mate_id:
        mate = row._mate.get(names)
    var end = len(row._data)
    var split = end + len(reference)
    dst.reserve(split + len(mate))
    dst.extend(row._data)
    dst.extend(reference)
    if len(mate):
        dst.extend(mate)
    return ByteRange(end, split)
