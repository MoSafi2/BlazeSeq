"""Borrowed and owned SAM records."""

from blazeseq.errors import ParseError
from blazeseq.alignment.decoded import DecodedAlignment, _DecodedPool
from blazeseq.alignment.fields import (
    AlignmentCigar,
    AlignmentQuality,
    AlignmentSequence,
    SAM,
    _CigarStats,
)
from blazeseq.alignment.reader import _EncodedRecord, _ReaderRow
from blazeseq.alignment.record import _ParsedScalars, _Core, _Layout
from blazeseq.alignment.tags import AlignmentTags
from .batch import SamBatch
from blazeseq.io import ByteRange


@fieldwise_init
struct SamView[o: ImmOrigin](_ParsedScalars, _ReaderRow):
    """Borrow a parsed SAM line until the next read. Auxiliary fields still need
    validation. Call `to_record()` to retain the encoded row.
    """

    comptime Record = SamRecord
    """Owned record type for retaining this row."""
    comptime Name[borrow: ImmOrigin] = StringSpan[origin=Self.o]
    """Query name borrowed from record bytes."""
    comptime Tags[borrow: ImmOrigin] = AlignmentTags[Self.o]
    """Encoded auxiliary fields."""
    comptime Sequence[borrow: ImmOrigin] = AlignmentSequence[Self.o, SAM]
    """Borrowed sequence type."""
    comptime Quality[b: ImmOrigin] = AlignmentQuality[Self.o, True]
    """Quality field representation for this encoding."""
    comptime Cigar[b: ImmOrigin] = AlignmentCigar[Self.o, False]
    """Operation representation for this encoding."""
    var _data: Span[Byte, Self.o]
    var _layout: _Layout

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
    @implicit
    def __init__[
        src: ImmOrigin
    ](
        out self: SamView[SamRecord._DataOrigin[src]],
        ref[src] record: SamRecord,
    ):
        """Borrow fields from an owned record for its lifetime without
        copying.
        """
        self = record.view()

    # Trait implementations
    @inline(.always)
    def _core(self) -> _Core:
        return self._layout.core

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

    def sequence[borrow: ImmOrigin](ref[borrow] self) -> Self.Sequence[borrow]:
        """Borrow bases in stored orientation, indexed as ASCII bytes."""
        return self._layout.sequence_view[SAM](self._data)

    def quality[borrow: ImmOrigin](ref[borrow] self) -> Self.Quality[borrow]:
        """Borrow Phred scores from the SAM quality field."""
        return self._layout.quality_view[SAM](self._data)

    def cigar[borrow: ImmOrigin](ref[borrow] self) raises -> Self.Cigar[borrow]:
        """Borrow the validated SAM CIGAR."""
        return self._layout.cigar_view[SAM](self._data)

    def tags[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> AlignmentTags[Self.o]:
        """Check the complete tag section before exposing any typed field.

        Retain the returned collection for repeated lookups on a deferred row.
        """
        return AlignmentTags(self.raw_tags(), packed=False)

    def _store(self, mut record: Self.Record):
        record.replace(self)

    comptime _Native = SamBatch

    def _append_encoded(self, mut batch: Self._Native) raises ParseError -> Int:
        batch._append(self)
        return len(self._data)

    def _append_decoded(
        self, mut pool: _DecodedPool, layout: _Layout
    ) raises ParseError -> Int:
        if not pool.fits[SAM](layout, self._data, self._data):
            raise ParseError("Decoded row exceeds field pool capacity")
        pool.append[SAM](self._data, self._data, layout)
        pool.end += 1
        return len(self._data)

    def _decode_into(self, mut record: DecodedAlignment, layout: _Layout):
        record._replace[SAM](self._data, self._data, layout)

    def to_record(self) -> SamRecord:
        """Copy the SAM line and parsed fields into independent storage. Deferred
        auxiliary checks still apply.
        """
        return SamRecord(self)

    # Public methods
    def validate(self) raises:
        """Finish all deferred checks without copying or decoding the row."""
        _ = self.tags()

    def _append_native_tags(self, mut dst: List[Byte], binary: Bool) -> Bool:
        if binary:
            return False
        var tags = self.raw_tags()
        if len(tags):
            dst.append(9)
            dst.extend(tags)
        return True

    def raw_tags(self) -> Span[Byte, Self.o]:
        """Native auxiliary bytes. This intentionally skips deferred checks."""
        return self._data[self._layout.tags_start :]


struct SamRecord(_EncodedRecord, _ParsedScalars):
    """Keep an encoded SAM line, parsed numbers and field ranges after the reader
    advances. Auxiliary fields can still fail on access. Use `validate()` to
    check them or read with `next_decoded()` for editable fields.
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
        Self._DataOrigin[borrow], SAM
    ]
    """Borrowed sequence type."""
    comptime Quality[borrow: ImmOrigin] = AlignmentQuality[
        Self._DataOrigin[borrow], True
    ]
    """Borrowed quality type."""
    comptime Cigar[borrow: ImmOrigin] = AlignmentCigar[
        Self._DataOrigin[borrow], False
    ]
    """Borrowed CIGAR type."""

    # Fields
    var _data: List[Byte]
    var _layout: _Layout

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
        self._data = List[Byte]()
        var empty = ByteRange(0, 0)
        self._layout = _Layout(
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

    def __init__[o: ImmOrigin](out self, row: SamView[o]):
        """Copy a view into an owned encoded record that survives the next
        read.
        """
        self = Self()
        self.replace(row)

    # Trait implementations
    def _core(self) -> _Core:
        return self._layout.core

    def qname[borrow: ImmOrigin](ref[borrow] self) raises -> Self.Name[borrow]:
        """Borrow the query name, empty for an unavailable name."""
        return self._layout.name.text(Span(self._data))

    def reference_name[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> Self.ReferenceName[borrow]:
        """Borrow the reference name, empty when absent."""
        return self._layout.reference.text(Span(self._data))

    def mate_reference_name[
        borrow: ImmOrigin
    ](ref[borrow] self) raises -> Self.ReferenceName[borrow]:
        """Borrow the mate reference name, resolving SAM equals notation."""
        return self._layout.mate.text(Span(self._data))

    def sequence[borrow: ImmOrigin](ref[borrow] self) -> Self.Sequence[borrow]:
        """Borrow bases in stored orientation, indexed as ASCII bytes."""
        return self._layout.sequence_view[SAM](Span(self._data))

    def quality[borrow: ImmOrigin](ref[borrow] self) -> Self.Quality[borrow]:
        """Borrow numeric Phred scores, empty when missing."""
        return self._layout.quality_view[SAM](Span(self._data))

    def cigar[borrow: ImmOrigin](ref[borrow] self) raises -> Self.Cigar[borrow]:
        """Borrow the logical CIGAR for typed iteration and formatting."""
        return self._layout.cigar_view[SAM](Span(self._data))

    def tags[borrow: ImmOrigin](ref[borrow] self) raises -> Self.Tags[borrow]:
        """Borrow checked tags. Reuse this collection for multiple lookups."""
        return AlignmentTags(self.raw_tags(), packed=False)

    # Public methods
    def replace[o: ImmOrigin](mut self, row: SamView[o]):
        """Replace the record while reusing its allocation."""
        self._data.clear()
        self._layout = row._layout
        self._data.extend(row._data)

    def view[
        borrow: ImmOrigin
    ](ref[borrow] self) -> SamView[Self._DataOrigin[borrow]]:
        """Borrow this record until it is replaced."""
        var data = Span(self._data)
        return SamView(data, self._layout)

    def validate(self) raises:
        """Finish any deferred checks on the retained encoded bytes."""
        _ = self.tags()

    def _append_native_tags(self, mut dst: List[Byte], binary: Bool) -> Bool:
        if binary:
            return False
        var tags = self.raw_tags()
        if len(tags):
            dst.append(9)
            dst.extend(tags)
        return True

    def raw_tags(self) -> Span[Byte, origin_of(self._data[0])]:
        """Native auxiliary bytes. This intentionally skips deferred checks."""
        return Span(self._data)[self._layout.tags_start :]
