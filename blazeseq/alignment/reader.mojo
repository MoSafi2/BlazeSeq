"""Owned alignment reads shared by SAM, BAM and indexed queries."""

from blazeseq.errors import ParseError, _report_diagnostic
from .record import AlignmentRecord, Alignment
from .header import AlignmentHeader
from blazeseq.io import VirtualOffset
from .pileup import Pileup
from .decoded import DecodedAlignment


trait _AlignmentReader(Deinitable, Movable):
    """Common checked and convenience APIs for readers and indexed queries."""

    comptime encoding: Int
    comptime Record = AlignmentRecord[Self.encoding]
    """Format-specific owner accepted by read_into()."""

    def _pileup_target(self, tid: Int, pos: Int, mut window: Int) -> Int:
        return pos

    def pileup(var self) -> Pileup[Self]:
        """Stream columns from a coordinate-sorted reader or indexed query.

        Transfer a named source with `^` because the pileup reads ahead.
        A temporary such as `BamReader("reads.bam").pileup()` needs no sigil.
        For indexed queries, `hits^.pileup()` clips columns to the requested
        intervals. Finish using each column before advancing.

        Example:
            ```mojo
            from blazeseq import BamReader

            var reader = BamReader("reads.bam")
            var pileup = reader^.pileup()
            while case .some(column) = pileup.next_column():
                print(column.reference_id, column.position, len(column))
            ```
        """
        return Pileup[Self](self^)

    def read_into(
        mut self, mut record: DecodedAlignment
    ) raises ParseError -> Bool:
        """Replace the owner on success. EOF and parse failures preserve it."""
        ...

    def read_into(
        mut self, mut record: AlignmentRecord[Self.encoding]
    ) raises ParseError -> Bool:
        """Replace the encoded owner on success only."""
        ...

    def next_record(
        mut self,
    ) raises ParseError -> Optional[AlignmentRecord[Self.encoding]]:
        """Read an independent encoded owner, returning None at clean EOF."""
        var record = AlignmentRecord[Self.encoding]()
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
    comptime Element = DecodedAlignment if Self.decoded else AlignmentRecord[
        Self.R.encoding
    ]
    comptime IteratorOwnedType = Self
    var src: Pointer[Self.R, Self.o]

    def __iter__(var self) -> Self:
        return self^

    def __next__(mut self) raises StopIteration -> Self.Element:
        try:
            comptime if Self.decoded:
                if case .some(var record) = self.src[].next_decoded():
                    return record^
            else:
                if case .some(var record) = self.src[].next_record():
                    return record^
        except err:
            _report_diagnostic(err)
        raise StopIteration()


trait _QueryRow(Alignment, Deinitable, ImplicitlyCopyable):
    def _store[e: Int](self, mut record: AlignmentRecord[e]):
        ...

    def _store_checked(self, mut record: DecodedAlignment):
        ...


trait _IndexSource(Movable):
    """Project the same interior origins as each concrete next_view()."""

    comptime _Row[o: MutOrigin, decoded: Bool]: _QueryRow

    def header(ref[_] self) -> ref[self] AlignmentHeader:
        ...

    def _first_offset(self) -> VirtualOffset:
        ...

    def tell(self) -> VirtualOffset:
        ...

    def next_view[
        o: MutOrigin
    ](ref[o] self) raises ParseError -> Optional[Self._Row[o, False]]:
        ...
