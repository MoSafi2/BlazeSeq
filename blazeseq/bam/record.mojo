"""Borrowed and owned BAM records."""

from blazeseq.alignment.decoded import DecodedAlignment
from blazeseq.alignment.fields import (
    AlignmentSequence,
    BAM,
)
from blazeseq.alignment.reader import _ReaderRow
from blazeseq.alignment.record import _Core, _Layout, _EncodedAlignment
from blazeseq.alignment.tags import AlignmentTags
from blazeseq.bam.decode import _BamBounds, _check_id
from blazeseq.bam.fields import _BamCigar, _BamQuality
from blazeseq.io import ByteRange


@fieldwise_init
struct BamView[
    o: ImmOrigin,
    h: ImmOrigin = o,
    retained: Bool = False,
](ImplicitlyCopyable, _EncodedAlignment, _ReaderRow):
    """Immutable borrowed alignment. Retain it with to_record() before advancing.

    Indexing checks the selected score or operation. Ordinary iteration
    checks the whole field first. Use cursor() for incremental checks or
    checked() to reuse a validated field. Use validate() for the entire row.
    """

    comptime Record = BamRecord
    comptime encoding = BAM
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
    comptime Quality[borrow: ImmOrigin] = _BamQuality[Self.o]
    comptime Cigar[borrow: ImmOrigin] = _BamCigar[Self.o]
    var _data: Span[Byte, Self.o]
    var _layout: _BamBounds
    var _names: ByteRange if Self.retained else Span[ByteRange, Self.h]
    var _references: Span[Byte, Self.h]

    # Trait implementations
    def write_to(self, mut writer: Some[Writer]):
        self._display_row(writer)

    def write_repr_to(self, mut writer: Some[Writer]):
        self.write_to(writer)

    # Lifecycle methods
    @implicit
    def __init__[
        src: ImmOrigin
    ](
        out self: BamView[BamRecord._DataOrigin[src], retained=True],
        ref[src] record: BamRecord,
    ):
        self = record.view()

    # Trait implementations
    @inline(.always)
    def _core(self) -> _Core:
        return self._layout.core(self._data)

    def _id(self, mate: Bool) raises -> Int:
        var core = self._core()
        var id = core.mate_id if mate else core.ref_id
        comptime if Self.retained:
            _check_id(id, self._ref_slice(mate))
        else:
            if id < -1 or id >= len(self._names):
                raise Error("Invalid BAM reference ID")
        return id

    def qname[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> StringSpan[origin=Self.o]:
        """Borrow the checked query name, empty for an unavailable name."""
        return self._layout.name(self._data).text(self._data)

    def reference_name[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> Self.ReferenceName[borrow]:
        """Borrow the reference name, empty when absent."""
        return self._reference_name(False)

    def mate_reference_name[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> Self.ReferenceName[borrow]:
        """Borrow the mate reference name, resolving SAM equals notation."""
        return self._reference_name(True)

    def sequence_length(self) -> Int:
        return self._layout.sequence_length()

    def sequence[
        borrow: ImmOrigin
    ](ref[borrow] self) -> AlignmentSequence[Self.o, Self.encoding]:
        """Borrow bases in stored orientation, indexed as ASCII bytes."""
        var b = self._layout
        return AlignmentSequence[Self.o, Self.encoding](
            self._data[Int(b.seq) : Int(b.qual)], b.sequence_length()
        )

    def quality[borrow: ImmOrigin](ref[borrow] self) -> Self.Quality[borrow]:
        """Borrow scores. BAM checks individual scores on indexing and all on iteration."""
        var b = self._layout
        return _BamQuality(self._data[Int(b.qual) : Int(b.aux)])

    def cigar[borrow: ImmOrigin](ref[borrow] self) raises -> Self.Cigar[borrow]:
        """Resolve CG if necessary. BAM operations are checked on use."""
        var b = self._layout
        var cigar = b.logical_cigar[False](self._data)
        return _BamCigar(cigar.get(self._data), b.sequence_length())

    def tags[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> AlignmentTags[Self.o]:
        """Check the complete tag section before exposing any typed field.

        Retain the returned collection for repeated lookups on a deferred row.
        """
        _ = self._layout.logical_cigar[True](self._data)
        return AlignmentTags(_checked=self.raw_tags(), packed=True)

    def _store[T: Movable](self, mut record: T):
        comptime assert T == BamRecord
        rebind[BamRecord](record).replace(self)

    def _store_checked(self, mut record: DecodedAlignment, layout: _Layout):
        record._replace[BAM](self._data, self._references, layout)

    def to_record(self) -> BamRecord:
        """Copy the body and referenced names into an independent owner."""
        return BamRecord(self)

    # Public methods
    def validate(self) raises:
        """Finish all deferred checks without copying or decoding the row."""
        _ = self._checked_layout()

    def raw_tags(self) -> Span[Byte, Self.o]:
        """Native auxiliary bytes. This intentionally skips deferred checks."""
        return self._data[Int(self._layout.aux) :]

    # Private helpers
    def _reference_name(self, mate: Bool) raises -> StringSpan[origin=Self.h]:
        var name = self._ref_slice(mate)
        var core = self._core()
        _check_id(core.mate_id if mate else core.ref_id, name)
        return name.text(self._references)

    @inline(.always)
    def _ref_slice(self, mate: Bool) -> ByteRange:
        var core = self._core()
        comptime if Self.retained:
            if mate and core.ref_id != core.mate_id:
                return ByteRange(self._names.end, len(self._references))
            return self._names
        else:
            var id = core.mate_id if mate else core.ref_id
            if id < 0 or id >= len(self._names):
                return ByteRange(0, 0)
            return self._names[id]

    @inline(.always)
    def _checked_layout(self) raises -> _Layout:
        return self._layout.checked(
            self._data,
            self._core(),
            self._ref_slice(False),
            self._ref_slice(True),
        )


struct BamRecord(Defaultable, Movable, _EncodedAlignment):
    """Own the BAM body and its reference names in one reusable allocation."""

    comptime encoding = BAM
    comptime _DataOrigin[borrow: ImmOrigin] = type_of(
        Span(Span[Self, borrow]()[0]._data)
    ).origin
    comptime _View[borrow: ImmOrigin] = BamView[
        Self._DataOrigin[borrow], retained=True
    ]
    comptime Name[borrow: ImmOrigin] = Self._View[borrow].Name[borrow]
    """Query name borrowed from record bytes."""
    comptime ReferenceName[borrow: ImmOrigin] = Self.Name[borrow]
    """Reference names borrowed from this record."""
    comptime Tags[borrow: ImmOrigin] = Self._View[borrow].Tags[borrow]
    """Encoded auxiliary fields."""
    comptime Sequence[borrow: ImmOrigin] = Self._View[borrow].Sequence[borrow]
    """Borrowed sequence type."""
    comptime Quality[borrow: ImmOrigin] = Self._View[borrow].Quality[borrow]
    """Borrowed quality type."""
    comptime Cigar[borrow: ImmOrigin] = Self._View[borrow].Cigar[borrow]
    """Borrowed CIGAR type."""

    # Fields
    var _data: List[Byte]
    var _layout: _BamBounds
    # RNAME follows the body. A distinct RNEXT occupies the tail.
    var _reference: ByteRange

    # Trait implementations
    def write_to(self, mut writer: Some[Writer]):
        self._display_row(writer)

    def write_repr_to(self, mut writer: Some[Writer]):
        self.write_to(writer)

    # Lifecycle methods
    def __init__(out self):
        """Create an unmapped record with missing fields."""
        self._data, self._layout, self._reference = _empty_bam()

    def __init__[
        o: ImmOrigin, h: ImmOrigin, r: Bool
    ](out self, row: BamView[o, h, r]):
        self._data = List[Byte]()
        self._layout = row._layout
        self._reference = _copy_bam(self._data, row)

    # Trait implementations
    def _core(self) -> _Core:
        return self._layout.core(Span(self._data))

    def _id(self, mate: Bool) raises -> Int:
        return self.view()._id(mate)

    def sequence_length(self) -> Int:
        return self._layout.sequence_length()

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

    def tags[borrow: ImmOrigin](ref[borrow] self) raises -> Self.Tags[borrow]:
        """Borrow checked tags. Reuse this collection for multiple lookups."""
        return self.view().tags()

    # Public methods
    def replace[
        o: ImmOrigin, h: ImmOrigin, r: Bool
    ](mut self, row: BamView[o, h, r]):
        """Replace the record while reusing its allocation."""
        self._data.clear()
        self._layout = row._layout
        self._reference = _copy_bam(self._data, row)

    def view[borrow: ImmOrigin](ref[borrow] self) -> Self._View[borrow]:
        """Borrow this record until it is replaced."""
        var data = Span(self._data)
        return Self._View[borrow](
            data[: self._reference.start], self._layout, self._reference, data
        )

    def validate(self) raises:
        """Finish any deferred checks on the retained encoded bytes."""
        self.view().validate()

    def raw_tags(self) -> Span[Byte, type_of(Span(self._data)).origin]:
        """Native auxiliary bytes. This intentionally skips deferred checks."""
        return self.view().raw_tags()


def _copy_bam[
    o: ImmOrigin, h: ImmOrigin, r: Bool
](mut dst: List[Byte], row: BamView[o, h, r]) -> ByteRange:
    """Append the body followed by RNAME and a distinct RNEXT."""
    var names = row._references
    var reference = row._ref_slice(False).get(names)
    var core = row._core()
    var mate = names[:0]
    if core.ref_id != core.mate_id:
        mate = row._ref_slice(True).get(names)
    var end = len(row._data)
    var split = end + len(reference)
    dst.reserve(split + len(mate))
    dst.extend(row._data)
    dst.extend(reference)
    if len(mate):
        dst.extend(mate)
    return ByteRange(end, split)


def _empty_bam() -> Tuple[List[Byte], _BamBounds, ByteRange]:
    """Minimal unmapped BAM body with absent name, sequence and qualities."""
    var data = List[Byte](length=34, fill=0)
    for j in range(8):
        data[j] = 255
        data[20 + j] = 255
    data[8] = 2
    data[9] = 255
    data[14] = 4
    data[32] = 42
    return data^, _BamBounds(34, 34, 34, 34), ByteRange(34, 34)
