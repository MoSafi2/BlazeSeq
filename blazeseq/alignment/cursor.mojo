"""Shared indexed alignment traversal with owned or borrowed plans."""

from blazeseq.errors import ParseError
from blazeseq.features import Interval, Region
from blazeseq.io import BufferedReader, VirtualOffset
from blazeseq.io.bgzf import _BgzfSource

from .batches import _RowBatches
from .index import Index
from .query import AlignmentQueryPlan, _PlanStorage
from .reader import _AlignmentReader, _Checked, _IndexSource


trait _QuerySource(_IndexSource):
    comptime _Source: _BgzfSource

    def _input(ref self) -> ref[self] BufferedReader[Self._Source]:
        ...

    def seek(mut self, position: VirtualOffset) raises:
        """Reposition the source at the supplied indexed offset."""
        ...

    def query[
        o: MutOrigin
    ](
        ref[o] self,
        index: Index,
        name: String,
        start: Int,
        end: Int,
    ) raises -> _Query[Self, o]:
        """Borrow the reader to select rows overlapping [start, end).

        Use zero-based offsets on a named reference. Use query_many() to avoid
        duplicates across overlapping intervals. Keep the reader available to
        the cursor until the last result has been consumed.

        ```mojo
        from blazeseq import BamReader, Index

        var reader = BamReader("reads.bam")
        var index = Index.discover("reads.bam")
        var hits = reader.query(index, "chr1", 0, 1000)
        while case .some(row) = hits.next_view():
            print(row.qname())
        ```
        """
        var plan = index._plan_one(
            self.header(), name, Interval._from_offsets(start, end)
        )
        return _Query(Pointer(to=self), plan^)

    def query[
        o: MutOrigin
    ](ref[o] self, index: Index, region: Region) raises -> _Query[Self, o]:
        """Traverse matches for one region. Use `query_many()` for a union or
        `execute()` to reuse an existing plan.
        """
        var plan = index.plan(self.header(), region)
        return _Query(Pointer(to=self), plan^)

    def query_many[
        o: MutOrigin
    ](ref[o] self, index: Index, regions: List[Region]) raises -> _Query[
        Self, o
    ]:
        """Visit each matching record once in file order. A row overlapping both
        [0, 100) and [90, 150) appears once. Query each interval separately to
        count it in both.
        """
        var plan = index.plan(self.header(), regions)
        return _Query(Pointer(to=self), plan^)

    def query_unmapped[
        o: MutOrigin
    ](
        ref[o] self, index: Index, *, include_placed: Bool = False
    ) raises -> _Query[Self, o]:
        """Select records without a mapped alignment.

        An unmapped flag and a missing position are different conditions.
        The default reads the unplaced tail. Include placed reads when you
        need every row flagged as unmapped, even one stored near its mate.

        Args:
            index: Index for this exact input.
            include_placed: Scan the entire file for flag-unmapped records
                instead of restricting the query to the unplaced tail.

        Returns:
            A cursor borrowing the reader. Traversal changes its position.

        Raises:
            Error: The index and reader are incompatible. Reading the
                returned cursor can also fail during traversal.

        ```mojo
        from blazeseq import BamReader, Index

        var reader = BamReader("reads.bam")
        var index = Index.discover("reads.bam")
        var hits = reader.query_unmapped(index, include_placed=True)
        while case .some(row) = hits.next_view():
            print(row.qname())
        ```
        """
        index._check(self.header())
        var plan = index.plan_unmapped(include_placed=include_placed)
        return _Query(Pointer(to=self), plan^)

    def execute[
        o: MutOrigin
    ](ref[o] self, plan: AlignmentQueryPlan) raises -> _Query[
        Self, o, type_of(plan._view())
    ]:
        """Borrow a plan and reposition the reader during iteration. Use the
        original indexed file. Matching reference counts alone cannot establish
        file identity.
        """
        if plan._sam.or_else(self.header()._sam) != self.header()._sam:
            raise Error("Alignment plan format mismatch")
        if plan._reference_count != self.header().reference_count():
            raise Error("Alignment plan reference count mismatch")
        return _Query(Pointer(to=self), plan._view())


struct _Query[
    S: _QuerySource, o: MutOrigin, P: _PlanStorage = AlignmentQueryPlan
](_AlignmentReader):
    """Borrow an alignment reader while traversing indexed chunks in file order.
    """

    # Compile-time members
    comptime encoding = Self.S.encoding
    comptime Record = Self.S.Record
    comptime _Row[borrow: MutOrigin] = Self.S._Row[Self.o]

    # Fields
    var _src: Pointer[Self.S, Self.o]
    var _plan: Self.P
    var _i: Int
    var _window: Int
    var _started: Bool
    var _failed: Bool

    # Lifecycle methods
    def __init__(out self, src: Pointer[Self.S, Self.o], var plan: Self.P):
        self._src = src
        self._plan = plan^
        self._i = 0
        self._window = 0
        self._started = False
        self._failed = False

    def batches(
        var self, *, max_records: Int = 4096
    ) raises -> _RowBatches[Self, False]:
        """Consume the remaining rows in order as native batches."""
        var h = self._src[].header().copy()
        return _RowBatches[Self, False](self^, h^, max_records)

    def decoded_batches(
        var self, *, max_records: Int = 4096
    ) raises -> _RowBatches[Self, True]:
        """Consume the remaining rows in order as decoded batches."""
        var h = self._src[].header().copy()
        return _RowBatches[Self, True](self^, h^, max_records)

    # Operators
    def __iter__(var self) -> Self:
        """Iterate from the current cursor position."""
        return self^

    def __next__(
        mut self,
    ) raises StopIteration -> Self.S._Row[Self.o]:
        """Return the next matching alignment or raise StopIteration at the
        end.
        """
        var rows = self.views()
        return rows.__next__()

    # Trait implementations
    def _pileup_target(self, tid: Int, pos: Int, mut window: Int) -> Int:
        return self._plan._pileup_target(tid, pos, window)

    def _next_view[
        decoded: Bool, borrow: MutOrigin
    ](
        ref[borrow] self, mut checked: _Checked[decoded]
    ) raises ParseError -> Optional[Self._Row[borrow]]:
        if self._failed:
            raise ParseError("Indexed query stopped after an earlier failure")
        self._failed = True
        while case .some(chunk) = self._plan._chunk(
            self._i, self._src[]._first_offset().packed
        ):
            # Indexed data is coordinate sorted. Skip both the unread tail
            # of the active chunk and any later chunks for expired windows.
            if self._window > chunk.last_window:
                self._started = False
                self._i += 1
                continue
            if not self._started:
                try:
                    var start = VirtualOffset(chunk.start)
                    self._src[].seek(start)
                    if chunk.end != ~UInt64(0):
                        self._src[]._input().source._hint_range(
                            start, VirtualOffset(chunk.end)
                        )
                except e:
                    raise ParseError(String(e), 1, 0, 0)
                self._started = True
            var offset = self._src[].tell().packed
            if offset < chunk.end and (offset & 65535) == 0:
                try:
                    ref buffer = self._src[]._input()
                    if not len(buffer):
                        buffer.source._prepare_chunk(chunk.end)
                except e:
                    raise ParseError(String(t"{e} at virtual offset {offset}"))
                offset = self._src[].tell().packed
            if offset >= chunk.end:
                self._started = False
                self._i += 1
                continue
            if case .some(row) = self._src[]._next_view[decoded](checked):
                # Compare the last byte, since the following boundary can
                # be encoded as either member end or next member start.
                ref buffer = self._src[]._input()
                if buffer.source._tell(len(buffer) + 1).packed >= chunk.end:
                    raise ParseError(
                        String(
                            t"Indexed chunk ends inside row at virtual offset"
                            t" {offset}"
                        )
                    )
                try:
                    # Decoded reads already validated the full CIGAR.
                    var span = Optional[Int]()
                    comptime if decoded:
                        span = checked.value().stats.span
                    if self._plan._matches(row, self._window, span):
                        self._failed = False
                        return row
                except e:
                    raise ParseError(String(t"{e} at virtual offset {offset}"))
            elif chunk.end == ~UInt64(0):
                self._i += 1
            else:
                raise ParseError("Unexpected EOF within indexed chunk", 1, 0, 0)
        self._failed = False
        return None
