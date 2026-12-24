"""Borrowed and owned SAM records."""

from blazeseq.alignment.decoded import DecodedAlignment
from blazeseq.alignment.fields import (
    AlignmentCigar,
    AlignmentQuality,
    AlignmentSequence,
    SAM,
    _CigarStats,
)
from blazeseq.alignment.reader import _ReaderRow
from blazeseq.alignment.record import _Core, _Layout, _EncodedAlignment
from blazeseq.alignment.tags import AlignmentTags, _validate_tags
from blazeseq.io import ByteRange


@fieldwise_init
struct SamView[o: ImmOrigin](ImplicitlyCopyable, _EncodedAlignment, _ReaderRow):
    """Borrow a parsed SAM line. Retain it with to_record() before advancing."""

    comptime Record = SamRecord
    comptime encoding = SAM
    comptime Name[borrow: ImmOrigin] = StringSpan[origin=Self.o]
    """Query name borrowed from record bytes."""
    comptime ReferenceName[borrow: ImmOrigin] = StringSpan[origin=Self.o]
    """Reference names borrowed from the SAM line."""
    comptime Tags[borrow: ImmOrigin] = AlignmentTags[Self.o]
    """Encoded auxiliary fields."""
    comptime Sequence[borrow: ImmOrigin] = AlignmentSequence[
        Self.o, Self.encoding
    ]
    """Borrowed sequence type."""
    comptime Quality[b: ImmOrigin] = AlignmentQuality[Self.o, True]
    comptime Cigar[b: ImmOrigin] = AlignmentCigar[Self.o, False]
    var _data: Span[Byte, Self.o]
    var _layout: _Layout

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
        out self: SamView[SamRecord._DataOrigin[src]],
        ref[src] record: SamRecord,
    ):
        self = record.view()

    # Trait implementations
    @inline(.always)
    def _core(self) -> _Core:
        return self._layout.core

    def _id(self, mate: Bool) raises -> Int:
        var core = self._core()
        return core.mate_id if mate else core.ref_id

    def qname[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> StringSpan[origin=Self.o]:
        """Borrow the checked query name, empty for an unavailable name."""
        return self._layout.name.text(self._data)

    def reference_name[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> Self.ReferenceName[borrow]:
        """Borrow the reference name, empty when absent."""
        return self._layout.reference.text(self._data)

    def mate_reference_name[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> Self.ReferenceName[borrow]:
        """Borrow the mate reference name, resolving SAM equals notation."""
        return self._layout.mate.text(self._data)

    def sequence_length(self) -> Int:
        return self._layout.sequence_length[Self.encoding]()

    def sequence[
        borrow: ImmOrigin
    ](ref[borrow] self) -> AlignmentSequence[Self.o, Self.encoding]:
        """Borrow bases in stored orientation, indexed as ASCII bytes."""
        return self._layout.sequence_view[Self.encoding](self._data)

    def quality[borrow: ImmOrigin](ref[borrow] self) -> Self.Quality[borrow]:
        """Borrow Phred scores from the SAM quality field."""
        return self._layout.quality_view[Self.encoding](self._data)

    def cigar[borrow: ImmOrigin](ref[borrow] self) raises -> Self.Cigar[borrow]:
        """Borrow the validated SAM CIGAR."""
        return self._layout.cigar_view[Self.encoding](self._data)

    def tags[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> AlignmentTags[Self.o]:
        """Check the complete tag section before exposing any typed field.

        Retain the returned collection for repeated lookups on a deferred row.
        """
        self.validate()
        return AlignmentTags(_checked=self.raw_tags(), packed=False)

    def _store[T: Movable](self, mut record: T):
        comptime assert T == SamRecord
        rebind[SamRecord](record).replace(self)

    def _store_checked(self, mut record: DecodedAlignment, layout: _Layout):
        record._replace[SAM](self._data, self._data, layout)

    def to_record(self) -> SamRecord:
        """Copy the row into independent storage."""
        return SamRecord(self)

    # Public methods
    def validate(self) raises:
        """Finish all deferred checks without copying or decoding the row."""
        if len(self.raw_tags()):
            _validate_tags(self.raw_tags(), False)

    def raw_tags(self) -> Span[Byte, Self.o]:
        """Native auxiliary bytes. This intentionally skips deferred checks."""
        return self._data[self._layout.tags_start :]


struct SamRecord(Defaultable, Movable, _EncodedAlignment):
    """Own the SAM line, parsed numbers and ranges into the line."""

    comptime encoding = SAM
    comptime _DataOrigin[borrow: ImmOrigin] = type_of(
        Span(Span[Self, borrow]()[0]._data)
    ).origin
    comptime _View[borrow: ImmOrigin] = SamView[Self._DataOrigin[borrow]]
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
    var _layout: _Layout

    # Trait implementations
    def write_to(self, mut writer: Some[Writer]):
        self._display_row(writer)

    def write_repr_to(self, mut writer: Some[Writer]):
        self.write_to(writer)

    # Lifecycle methods
    def __init__(out self):
        """Create an unmapped record with missing fields."""
        self._data = List[Byte]()
        self._layout = _empty_sam()

    def __init__[o: ImmOrigin](out self, row: SamView[o]):
        self._data = List[Byte]()
        self._layout = row._layout
        self._data.extend(row._data)

    # Trait implementations
    def _core(self) -> _Core:
        return self._layout.core

    def _id(self, mate: Bool) raises -> Int:
        return self.view()._id(mate)

    def sequence_length(self) -> Int:
        return self._layout.sequence_length[SAM]()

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
    def replace[o: ImmOrigin](mut self, row: SamView[o]):
        """Replace the record while reusing its allocation."""
        self._data.clear()
        self._layout = row._layout
        self._data.extend(row._data)

    def view[borrow: ImmOrigin](ref[borrow] self) -> Self._View[borrow]:
        """Borrow this record until it is replaced."""
        var data = Span(self._data)
        return Self._View[borrow](data, self._layout)

    def validate(self) raises:
        """Finish any deferred checks on the retained encoded bytes."""
        self.view().validate()

    def raw_tags(self) -> Span[Byte, type_of(Span(self._data)).origin]:
        """Native auxiliary bytes. This intentionally skips deferred checks."""
        return self.view().raw_tags()


def _empty_sam() -> _Layout:
    var empty = ByteRange(0, 0)
    return _Layout(
        empty,
        empty,
        empty,
        _CigarStats(0, 0, 0),
        empty,
        empty,
        empty,
        0,
        _Core.missing(),
    )
