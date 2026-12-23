"""Normalized genomic intervals and BGZF file ranges for indexed reads."""

from .record import Alignment


trait _Range(Deinitable, ImplicitlyCopyable):
    def before(self, other: Self) -> Bool:
        ...

    def absorb(mut self, other: Self) -> Bool:
        ...


@fieldwise_init
struct _Interval(_Range):
    var id: Int
    var start: Int
    var end: Int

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
struct _Chunk(_Range):
    var start: UInt64
    var end: UInt64

    def before(self, other: Self) -> Bool:
        return self.start <= other.start

    def absorb(mut self, other: Self) -> Bool:
        if other.start > self.end:
            return False
        self.end = max(self.end, other.end)
        return True


def _merge[T: _Range](mut chunks: List[T]):
    # Sort and union genomic intervals or virtual file ranges.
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
    var j = 0
    for i in range(1, n):
        var chunk = chunks[i]
        if not chunks[j].absorb(chunk):
            j += 1
            chunks[j] = chunk
    while len(chunks) > j + 1:
        _ = chunks.pop()


def _first_window(windows: Span[_Interval, _], tid: Int, pos: Int) -> Int:
    # Within each reference merged windows have strictly increasing ends.
    var lo = 0
    var hi = len(windows)
    while lo < hi:
        var mid = (lo + hi) // 2
        ref w = windows[mid]
        if w.id < tid or (w.id == tid and w.end <= pos):
            lo = mid + 1
        else:
            hi = mid
    return lo


trait _PlanStorage(Deinitable, Movable):
    def _pileup_target(self, tid: Int, pos: Int, mut window: Int) -> Int:
        ...

    def _chunk(self, i: Int, first: UInt64) -> Optional[_Chunk]:
        ...

    def _matches[A: Alignment](self, ref row: A) raises -> Bool:
        ...


enum _QueryMode(Equatable, ImplicitlyCopyable):
    case regions
    case unplaced
    case unmapped


@fieldwise_init
struct AlignmentQueryPlan(_PlanStorage):
    """Reusable selection for one indexed file. Owns no reader or index."""

    var _windows: List[_Interval]
    var _chunks: List[_Chunk]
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

    def _chunk(self, i: Int, first: UInt64) -> Optional[_Chunk]:
        return self._view()._chunk(i, first)

    def _matches[A: Alignment](self, ref row: A) raises -> Bool:
        return self._view()._matches(row)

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
    var _windows: Span[_Interval, Self.w]
    var _chunks: Span[_Chunk, Self.c]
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

    def _chunk(self, i: Int, first: UInt64) -> Optional[_Chunk]:
        if i >= len(self._chunks):
            return None
        var chunk = self._chunks[i]
        if self._mode != _QueryMode.regions:
            chunk.start = max(first, chunk.start)
        return chunk

    def _matches[A: Alignment](self, ref row: A) raises -> Bool:
        match self._mode:
            case .unplaced:
                return not row.reference_id()
            case .unmapped:
                return row.flags().is_unmapped()
            case .regions:
                pass
        var id = row.reference_id().or_else(-1)
        var pos = row.position().or_else(-1)
        if id < 0 or pos < 0:
            return False
        var i = 0 if len(self._windows) == 1 else _first_window(
            self._windows, id, pos
        )
        if i == len(self._windows):
            return False
        ref window = self._windows[i]
        # Only the earliest possible window can improve the overlap test.
        return (
            id == window.id
            and pos < window.end
            and row.overlap_end().or_else(-1) > window.start
        )
