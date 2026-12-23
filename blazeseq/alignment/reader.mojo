"""Alignment traversal shared by SAM, BAM and indexed queries."""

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

    comptime _Row[borrow: MutOrigin, decoded: Bool]: _ReaderRow

    def _next_view[
        decoded: Bool, borrow: MutOrigin
    ](ref[borrow] self) raises ParseError -> Optional[
        Self._Row[borrow, decoded]
    ]:
        ...

    @inline(.always)
    def next_view[
        borrow: MutOrigin
    ](ref[borrow] self) raises ParseError -> Optional[Self._Row[borrow, False]]:
        """Borrow a bounded row. Field access checks its contents."""
        return self._next_view[False]()

    def read_into(
        mut self, mut record: DecodedAlignment
    ) raises ParseError -> Bool:
        """Replace the decoded owner on success. Preserve it on EOF or error."""
        guard case .some(row) = self._next_view[True]() else:
            return False
        row._store_checked(record)
        return True

    def read_into(
        mut self, mut record: AlignmentRecord[Self.encoding]
    ) raises ParseError -> Bool:
        """Preserve the previous record on EOF or error."""
        guard case .some(row) = self.next_view() else:
            return False
        row._store(record)
        return True

    def views[borrow: MutOrigin](ref[borrow] self) -> _Views[Self, borrow]:
        """Iterate borrowed alignments. Report a parse error and stop."""
        return _Views(Pointer(to=self))

    def next_record(
        mut self,
    ) raises ParseError -> Optional[AlignmentRecord[Self.encoding]]:
        """Read an independent encoded owner, returning None at clean EOF."""
        if case .some(row) = self.next_view():
            return row.to_record[Self.encoding]()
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


trait _ReaderRow(Alignment, Deinitable, ImplicitlyCopyable):
    def to_record[e: Int](self) -> AlignmentRecord[e]:
        ...

    def _store[e: Int](self, mut record: AlignmentRecord[e]):
        ...

    def _store_checked(self, mut record: DecodedAlignment):
        ...


trait _IndexSource(_AlignmentReader):
    """A positioned reader that can supply index boundaries."""

    def header(ref[_] self) -> ref[self] AlignmentHeader:
        ...

    def _first_offset(self) -> VirtualOffset:
        ...

    def tell(self) -> VirtualOffset:
        ...


@fieldwise_init
struct _Views[R: _AlignmentReader, o: MutOrigin](Movable):
    var src: Pointer[Self.R, Self.o]

    def __iter__(var self) -> Self:
        return self^

    def __next__(
        mut self,
    ) raises StopIteration -> Self.R._Row[Self.o, False]:
        try:
            if case .some(row) = self.src[].next_view():
                return row
        except err:
            _report_diagnostic(err)
        raise StopIteration()

    def enumerate(var self, start: Int = 0) -> _Enumerate[Self.R, Self.o]:
        return _Enumerate(self^, start)


@fieldwise_init
struct _Enumerate[R: _AlignmentReader, o: MutOrigin](Movable):
    var cursor: _Views[Self.R, Self.o]
    var index: Int

    def __iter__(var self) -> Self:
        return self^

    def __next__(
        mut self,
    ) raises StopIteration -> Tuple[Int, type_of(self.cursor.__next__())]:
        var i = self.index
        self.index += 1
        return i, self.cursor.__next__()
