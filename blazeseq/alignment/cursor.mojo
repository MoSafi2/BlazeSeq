"""Shared indexed alignment traversal with owned or borrowed plans."""

from blazeseq.errors import ParseError, _report_diagnostic
from blazeseq.io import VirtualOffset
from .index import Index, Region
from .query import AlignmentQueryPlan, _PlanStorage
from .reader import _AlignmentReader, _IndexSource
from .record import AlignmentRecord
from .decoded import DecodedAlignment


trait _QuerySource(_AlignmentReader, _IndexSource):
    def _next_view[
        decoded: Bool, o: MutOrigin
    ](ref[o] self) raises ParseError -> Optional[Self._Row[o, decoded]]:
        ...

    def _last_byte(self) -> VirtualOffset:
        """Position of the last byte consumed by a successful row read."""
        ...

    def seek(mut self, position: VirtualOffset) raises:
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
        """Select overlaps with one zero-based, half-open interval."""
        return self.query(index, Region(name.copy(), start, end))

    def query[
        o: MutOrigin
    ](ref[o] self, index: Index, region: Region) raises -> _Query[Self, o]:
        """Build a private plan and traverse its matching records."""
        var plan = index.plan(self.header(), region)
        return _Query(Pointer(to=self), plan^, 0, False, False)

    def query_many[
        o: MutOrigin
    ](ref[o] self, index: Index, regions: List[Region]) raises -> _Query[
        Self, o
    ]:
        """Visit the union of intervals in file order, once per record."""
        var plan = index.plan(self.header(), regions)
        return _Query(Pointer(to=self), plan^, 0, False, False)

    def query_unmapped[
        o: MutOrigin
    ](
        ref[o] self, index: Index, *, include_placed: Bool = False
    ) raises -> _Query[Self, o]:
        """Read the unplaced tail or scan all flag-unmapped rows if requested.
        """
        index._check(self.header())
        var plan = index.plan_unmapped(include_placed=include_placed)
        return _Query(Pointer(to=self), plan^, 0, False, False)

    def execute[
        o: MutOrigin
    ](ref[o] self, plan: AlignmentQueryPlan) raises -> _Query[
        Self, o, type_of(plan._view())
    ]:
        """Borrow a plan built for this exact input and reposition this reader on iteration.
        """
        if plan._sam.or_else(self.header()._sam) != self.header()._sam:
            raise Error("Alignment plan format mismatch")
        if plan._reference_count != self.header().reference_count():
            raise Error("Alignment plan reference count mismatch")
        return _Query(Pointer(to=self), plan._view(), 0, False, False)


@fieldwise_init
struct _Query[
    S: _QuerySource, o: MutOrigin, P: _PlanStorage = AlignmentQueryPlan
](_AlignmentReader):
    """Borrow an alignment reader while traversing indexed chunks in file order.
    """

    comptime encoding = Self.S.encoding
    var _src: Pointer[Self.S, Self.o]
    var _plan: Self.P
    var _i: Int
    var _started: Bool
    var _failed: Bool

    def _pileup_target(self, tid: Int, pos: Int, mut window: Int) -> Int:
        return self._plan._pileup_target(tid, pos, window)

    def next_view(
        mut self,
    ) raises ParseError -> Optional[Self.S._Row[Self.o, False]]:
        """Return the next matching borrowed alignment or propagate errors."""
        return self._next_view[False]()

    def _next_view[
        decoded: Bool
    ](mut self) raises ParseError -> Optional[Self.S._Row[Self.o, decoded]]:
        if self._failed:
            raise ParseError("Indexed query stopped after an earlier failure")
        self._failed = True
        while case .some(chunk) = self._plan._chunk(
            self._i, self._src[]._first_offset().packed
        ):
            if not self._started:
                try:
                    self._src[].seek(VirtualOffset(chunk.start))
                except e:
                    raise ParseError(String(e), 1, 0, 0)
                self._started = True
            var offset = self._src[].tell().packed
            if offset >= chunk.end:
                self._started = False
                self._i += 1
                continue
            if case .some(row) = self._src[]._next_view[decoded]():
                # Compare the last byte, since the following boundary can
                # be encoded as either member end or next member start.
                if self._src[]._last_byte().packed >= chunk.end:
                    raise ParseError(
                        String(
                            "Indexed chunk ends inside row at virtual offset ",
                            offset,
                        )
                    )
                try:
                    if self._plan._matches(row):
                        self._failed = False
                        return row
                except e:
                    raise ParseError(String(e, " at virtual offset ", offset))
            elif chunk.end == ~UInt64(0):
                self._i += 1
            else:
                raise ParseError("Unexpected EOF within indexed chunk", 1, 0, 0)
        self._failed = False
        return None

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

    def views(mut self) -> _QueryViews[Self.S, Self.o, origin_of(self), Self.P]:
        """Borrow this cursor to iterate matching alignments."""
        return _QueryViews(Pointer(to=self))

    def __iter__(var self) -> Self:
        return self^

    def __next__(
        mut self,
    ) raises StopIteration -> Self.S._Row[Self.o, False]:
        try:
            if case .some(row) = self.next_view():
                return row
        except err:
            _report_diagnostic(err)
        raise StopIteration()


@fieldwise_init
struct _QueryViews[
    S: _QuerySource, reader: MutOrigin, cursor: MutOrigin, P: _PlanStorage
](Movable):
    var src: Pointer[_Query[Self.S, Self.reader, Self.P], Self.cursor]

    def __iter__(var self) -> Self:
        return self^

    def __next__(
        mut self,
    ) raises StopIteration -> type_of(self.src[].__next__()):
        return self.src[].__next__()
