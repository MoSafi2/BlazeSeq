"""Normalized genomic intervals and BGZF file ranges for indexed reads."""

from .record import Alignment


trait _Ordered(Deinitable, ImplicitlyCopyable):
    def before(self, other: Self) -> Bool:
        ...


trait _Range(_Ordered):
    def absorb(mut self, other: Self) -> Bool:
        ...


@fieldwise_init
struct _ResolvedRegion(_Range):
    """Signed coordinates match alignment offsets after index range validation.
    """

    var id: Int
    var start: Int
    var end: Int

    def precedes(self, tid: Int, pos: Int) -> Bool:
        return self.id < tid or (self.id == tid and self.end <= pos)

    def before(self, other: Self) -> Bool:
        return self.id < other.id or (
            self.id == other.id and self.start <= other.start
        )

    def absorb(mut self, other: Self) -> Bool:
        if self.id != other.id or other.start > self.end:
            return False
        self.end = max(self.end, other.end)
        return True


@fieldwise_init
struct _Chunk(ImplicitlyCopyable):
    var start: UInt64
    var end: UInt64


@fieldwise_init
struct _PlannedChunk(_Range):
    var start: UInt64
    var end: UInt64
    var last_window: Int

    def before(self, other: Self) -> Bool:
        return self.start <= other.start

    def absorb(mut self, other: Self) -> Bool:
        if other.start > self.end:
            return False
        # The union remains relevant until all contributing windows expire.
        self.last_window = max(self.last_window, other.last_window)
        self.end = max(self.end, other.end)
        return True


def _sort[T: _Ordered](mut chunks: List[T]):
    var n = len(chunks)
    if n < 2:
        return
    var temp = List[T](length=n, fill=chunks[0])
    var width = 1
    while width < n:
        for start in range(0, n, width * 2):
            var mid = min(start + width, n)
            var end = min(mid + width, n)
            var a = start
            var b = mid
            for k in range(start, end):
                if a < mid and (b == end or chunks[a].before(chunks[b])):
                    temp[k] = chunks[a]
                    a += 1
                else:
                    temp[k] = chunks[b]
                    b += 1
        chunks, temp = temp^, chunks^
        width *= 2


def _merge[T: _Range](mut chunks: List[T]):
    # Union genomic intervals or virtual file ranges.
    _sort(chunks)
    var j = 0
    for i in range(1, len(chunks)):
        var chunk = chunks[i]
        if not chunks[j].absorb(chunk):
            j += 1
            chunks[j] = chunk
    while len(chunks) > j + 1:
        _ = chunks.pop()


trait _PlanStorage(Deinitable, Movable):
    def _pileup_target(self, tid: Int, pos: Int, mut window: Int) -> Int:
        ...

    def _chunk(self, i: Int, first: UInt64) -> Optional[_PlannedChunk]:
        ...

    def _matches[
        A: Alignment
    ](self, ref row: A, mut window: Int) raises -> Bool:
        ...


enum _QueryMode(Equatable, ImplicitlyCopyable):
    case regions
    case unplaced
    case unmapped


@fieldwise_init
struct AlignmentQueryPlan(_PlanStorage):
    """Reusable selection for one indexed file. Owns no reader or index."""

    var _windows: List[_ResolvedRegion]
    var _chunks: List[_PlannedChunk]
    var _reference_count: Int
    var _mode: _QueryMode
    var _sam: Optional[Bool]

    def _view(
        self,
    ) -> _PlanView[
        type_of(Span(self._windows)).origin, type_of(Span(self._chunks)).origin
    ]:
        return _PlanView(Span(self._windows), Span(self._chunks), self._mode)

    def _pileup_target(self, tid: Int, pos: Int, mut window: Int) -> Int:
        return self._view()._pileup_target(tid, pos, window)

    def _chunk(self, i: Int, first: UInt64) -> Optional[_PlannedChunk]:
        return self._view()._chunk(i, first)

    def _matches[
        A: Alignment
    ](self, ref row: A, mut window: Int) raises -> Bool:
        return self._view()._matches(row, window)

    def interval_count(self) -> Int:
        """Return the number of disjoint genomic intervals after normalization.
        """
        return len(self._windows)

    def chunk_count(self) -> Int:
        """Return the number of disjoint candidate file ranges."""
        return len(self._chunks)


@fieldwise_init
struct _PlanView[w: ImmOrigin, c: ImmOrigin](_PlanStorage):
    # Borrow the list elements so replacing an active plan invalidates the cursor.
    var _windows: Span[_ResolvedRegion, Self.w]
    var _chunks: Span[_PlannedChunk, Self.c]
    var _mode: _QueryMode

    def _pileup_target(self, tid: Int, pos: Int, mut window: Int) -> Int:
        while window < len(self._windows):
            var w = self._windows[window]
            if w.id > tid:
                break
            if w.id == tid and pos < w.end:
                return max(pos, w.start)
            window += 1
        return Int.max

    def _chunk(self, i: Int, first: UInt64) -> Optional[_PlannedChunk]:
        if i >= len(self._chunks):
            return None
        var chunk = self._chunks[i]
        if self._mode != _QueryMode.regions:
            chunk.start = max(first, chunk.start)
        return chunk

    def _matches[
        A: Alignment
    ](self, ref row: A, mut window: Int) raises -> Bool:
        match self._mode:
            case .unplaced:
                return not row.reference_id()
            case .unmapped:
                return row.flags().is_unmapped()
            case .regions:
                pass
        var id = row.reference_id().or_else(-1)
        var pos = row.start().or_else(-1)
        if id < 0 or pos < 0:
            return False
        # The disjoint windows are ordered by end as well as start.
        # Recover the first possible match if coordinates went backwards.
        if window and not self._windows[window - 1].precedes(id, pos):
            var hi = window
            window = 0
            while window < hi:
                var mid = (window + hi) // 2
                if self._windows[mid].precedes(id, pos):
                    window = mid + 1
                else:
                    hi = mid
        while window < len(self._windows):
            var w = self._windows[window]
            if not w.precedes(id, pos):
                return w.id == id and row.overlap_end().or_else(-1) > w.start
            window += 1
        return False
