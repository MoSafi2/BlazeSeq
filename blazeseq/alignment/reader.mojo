"""Owned alignment reads shared by SAM, BAM and indexed queries."""

from blazeseq.errors import ParseError, _report_diagnostic
from .record import AlignmentRecord
from .decoded import DecodedAlignment


trait _AlignmentReader(Movable):
    """Common checked and convenience APIs for readers and indexed queries."""

    def read_into(
        mut self, mut record: DecodedAlignment
    ) raises ParseError -> Bool:
        """Replace the owner on success. EOF and parse failures preserve it."""
        ...

    def read_into(
        mut self, mut record: AlignmentRecord
    ) raises ParseError -> Bool:
        """Replace the encoded owner on success only."""
        ...

    def next_record(mut self) raises ParseError -> Optional[AlignmentRecord]:
        """Read an independent encoded owner, returning None at clean EOF."""
        var record = AlignmentRecord()
        if self.read_into(record):
            return record^
        return None

    def next_decoded(mut self) raises ParseError -> Optional[DecodedAlignment]:
        """Read an independent decoded owner, returning None at clean EOF."""
        var record = DecodedAlignment()
        if self.read_into(record):
            return record^
        return None

    def records[
        src: MutOrigin
    ](ref[src] self) -> _OwnedRecords[Self, src, False]:
        """Yield independent encoded alignments. Report a parse error and stop.
        """
        return _OwnedRecords[Self, src, False](Pointer(to=self))

    def decoded_records[
        src: MutOrigin
    ](ref[src] self) -> _OwnedRecords[Self, src, True]:
        """Yield independent decoded alignments. Report a parse error and stop.
        """
        return _OwnedRecords[Self, src, True](Pointer(to=self))


@fieldwise_init
struct _OwnedRecords[R: _AlignmentReader, o: MutOrigin, decoded: Bool](
    IterableOwned, Iterator
):
    comptime Element = DecodedAlignment if Self.decoded else AlignmentRecord
    comptime IteratorOwnedType = Self
    var src: Pointer[Self.R, Self.o]

    def __iter__(var self) -> Self:
        return self^

    def __next__(mut self) raises StopIteration -> Self.Element:
        try:
            comptime if Self.decoded:
                var item = self.src[].next_decoded()
                if item:
                    return item.take()
            else:
                var item = self.src[].next_record()
                if item:
                    return item.take()
        except err:
            _report_diagnostic(err)
        raise StopIteration()
