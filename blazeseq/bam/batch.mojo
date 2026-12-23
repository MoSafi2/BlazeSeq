"""Consuming sequential BAM traversals over immutable input windows."""

from std.ffi import external_call
from std.memory import ArcPointer, OwnedPointer
from blazeseq.alignment import AlignmentHeader, AlignmentView, BAM
from blazeseq.alignment.decoded import _DecodedPool, DecodedAlignmentView
from blazeseq.alignment.fields import _le32
from blazeseq.alignment.record import _Packed
from blazeseq.errors import ParseError, _report_diagnostic
from blazeseq.io import Reader
from blazeseq.io.readers import _can_prefetch, read_into_span
from blazeseq.io.bgzf import _BgzfSource, _group_count, _LIMIT
from blazeseq.io._pool import (
    _Opaque,
    _check,
    _Pool,
    _Ring,
    _Task,
    _Handle,
    _field_slots,
    _ready,
    _wait,
    _submit,
)
from .decode import _BamBounds, _body_size
from .reader import BamReader


# Soft limit on speculative field work. An oversized row runs alone.
comptime _BUDGET = 64 * 1024 * 1024
comptime _RAW = 256 * 1024


@fieldwise_init
struct _Body(ImplicitlyCopyable):
    var position: Int64
    var start: Int32
    var end: Int32
    var bounds: _BamBounds


# A cache miss allocates normally. A retained window never blocks progress.
comptime _CACHE_SLOTS = 16


struct _Storage(Movable):
    var data: List[Byte]
    var rows: List[_Body]
    var split: List[Byte]

    def __init__(out self):
        self.data = List[Byte]()
        self.rows = List[_Body]()
        self.split = List[Byte]()


struct _FreeList(Movable):
    var mutex: _Opaque
    var items: List[_Storage]
    var closed: Bool

    def __init__(out self):
        self.mutex = _Opaque(fill=0)
        self.items = List[_Storage](capacity=_CACHE_SLOTS)
        self.closed = False


struct _WindowCache(Movable):
    # Windows may be released on a decode worker or after the traversal.
    # The ARC owner keeps the mutex at a stable address. The mutable
    # pointer is private and access to the free list is serialized.
    var _owner: OwnedPointer[_FreeList]
    var _p: Pointer[_FreeList, MutUntrackedOrigin]

    def __init__(out self) raises:
        var state = OwnedPointer(_FreeList())
        if external_call["pthread_mutex_init", Int32](
            Pointer(to=state[].mutex), Int(0)
        ):
            raise Error("Cannot initialize BAM window cache")
        self._owner = state^
        self._p = Pointer(to=self._owner[]).unsafe_origin_cast[
            MutUntrackedOrigin
        ]()

    def _lock(self):
        _check(
            external_call["pthread_mutex_lock", Int32](
                Pointer(to=self._p[].mutex)
            )
        )

    def _unlock(self):
        _check(
            external_call["pthread_mutex_unlock", Int32](
                Pointer(to=self._p[].mutex)
            )
        )

    def take(self) -> _Storage:
        var storage = _Storage()
        self._lock()
        if len(self._p[].items):
            storage = self._p[].items.pop()
        self._unlock()
        return storage^

    def put(self, var storage: _Storage):
        # Drop oversized raw windows, descriptor arrays and split records
        # before locking. A full cache simply releases the incoming lists.
        if storage.data.capacity() > _RAW:
            storage.data = List[Byte]()
        if storage.rows.capacity() > 2048:
            storage.rows = List[_Body]()
        if storage.split.capacity() > _LIMIT:
            storage.split = List[Byte]()
        storage.rows.clear()
        storage.split.clear()
        self._lock()
        if not self._p[].closed and len(self._p[].items) < _CACHE_SLOTS:
            self._p[].items.append(storage^)
        self._unlock()

    def close(self):
        # A single retained batch must not pin the free buffers.
        var unused = List[_Storage]()
        self._lock()
        self._p[].closed = True
        swap(unused, self._p[].items)
        self._unlock()

    def __deinit__(deinit self):
        _check(
            external_call["pthread_mutex_destroy", Int32](
                Pointer(to=self._p[].mutex)
            )
        )


struct _Window(Movable):
    # Only the first row can start in a previous member. Its split
    # allocation includes the length word. All other bodies borrow data.
    var storage: _Storage
    var header: ArcPointer[AlignmentHeader]
    var cache: ArcPointer[_WindowCache]

    def __init__(
        out self,
        var header: ArcPointer[AlignmentHeader],
        var cache: ArcPointer[_WindowCache],
    ):
        self.storage = cache[].take()
        self.header = header^
        self.cache = cache^

    def __deinit__(deinit self):
        self.cache[].put(self.storage^)

    def _data(
        self, i: Int
    ) -> Span[Byte, origin_of(self.storage.data[0], self.storage.split[0])]:
        ref body = self.storage.rows[i]
        if body.start < 0:
            return Span(self.storage.split)[4:]
        return Span(self.storage.data)[Int(body.start) : Int(body.end)]

    def row(
        self, i: Int
    ) -> AlignmentView[
        type_of(self._data(0)).origin,
        origin_of(self.header[]._bytes[0], self.header[]._locations[0]),
        BAM,
    ]:
        var names, locations = self.header[]._dictionary()
        return AlignmentView[
            type_of(self._data(0)).origin, type_of(names).origin, BAM
        ](
            self._data(i),
            _Packed(self.storage.rows[i].bounds, locations),
            names,
        )

    def estimate(self, i: Int) -> Int:
        # Text and typed arrays fit in the source size. Four-byte tags
        # can expand to 24-byte entries. Include both resolved names.
        var data = self._data(i)
        var cost = 128 + 8 * len(data)
        for offset in range(0, 21, 20):
            var id = _le32(data, offset)
            if id < len(self.header[]._locations):
                ref loc = self.header[]._locations[id]
                cost += loc.end - loc.start
        return cost

    def range_size(
        self, start: Int, limit: Int, remaining: Int, empty: Bool
    ) -> Tuple[Int, Int]:
        # A single oversized row can run alone. Otherwise defer until it fits.
        var n = min(len(self.storage.rows) - start, limit)
        var charge = 0
        for j in range(n):
            var extra = self.estimate(start + j)
            if charge + extra > remaining:
                if j == 0 and empty:
                    return 1, extra
                return j, charge
            charge += extra
        return n, charge


struct _Framer(Movable):
    var partial: List[Byte]
    var position: Int64
    var number: Int
    var maximum: Int

    def __init__(out self, position: Int64, number: Int, maximum: Int):
        self.partial = List[Byte]()
        self.position = position
        self.number = number
        self.maximum = maximum

    def frame(mut self, mut window: _Window) raises:
        var data = Span(window.storage.data)
        var i = 0
        if len(self.partial):
            if len(self.partial) < 4:
                i = min(4 - len(self.partial), len(data))
                self.partial.extend(data[:i])
                if len(self.partial) < 4:
                    return
            var size = _body_size(_le32(Span(self.partial), 0), self.maximum)
            var n = min(len(data) - i, 4 + size - len(self.partial))
            self.partial.extend(data[i : i + n])
            i += n
            if len(self.partial) < size + 4:
                return
            swap(self.partial, window.storage.split)
            var bounds = _BamBounds.scan(Span(window.storage.split)[4:])
            window.storage.rows.append(_Body(self.position, -1, 0, bounds))
            self.position += Int64(size + 4)
            self.number += 1
        while i + 4 <= len(data):
            var size = _body_size(_le32(data, i), self.maximum)
            var end = i + 4 + size
            if end > len(data):
                break
            var bounds = _BamBounds.scan(data[i + 4 : end])
            window.storage.rows.append(
                _Body(self.position, Int32(i + 4), Int32(end), bounds)
            )
            self.position += Int64(size + 4)
            self.number += 1
            i = end
        if i < len(data):
            self.partial.extend(data[i:])


@fieldwise_init
struct AlignmentBatch(Movable, Sized):
    """Retainable encoded BAM rows. Views borrow this batch."""

    var _window: ArcPointer[_Window]
    var _start: Int
    var _end: Int

    def __len__(self) -> Int:
        return self._end - self._start

    def _at(self, i: Int) -> type_of(self._window[].row(0)):
        return self._window[].row(self._start + i)

    def __getitem__(self, i: Int) raises -> type_of(self._at(0)):
        """Borrow one row using a zero-based index."""
        if i < 0 or i >= len(self):
            raise Error("Invalid alignment batch index")
        return self._at(i)

    def __iter__(ref[_] self) -> _AlignmentRows[origin_of(self)]:
        return _AlignmentRows(Pointer(to=self), 0)


@fieldwise_init
struct _Group(Movable):
    var end: Int
    var pool: _DecodedPool


struct DecodedBatch(Movable, Sized):
    """Retainable ordered groups of pooled fields. Rows borrow their group."""

    var _groups: List[_Group]

    def __init__(out self):
        self._groups = List[_Group]()

    def __len__(self) -> Int:
        return self._groups[len(self._groups) - 1].end if len(
            self._groups
        ) else 0

    def _row(
        self, group: Int, i: Int
    ) -> DecodedAlignmentView[origin_of(self._groups[0].pool)]:
        return DecodedAlignmentView(Pointer(to=self._groups[group].pool), i)

    def __getitem__(self, i: Int) raises -> type_of(self._row(0, 0)):
        """Borrow a zero-based row in logarithmic time in the group count."""
        if i < 0 or i >= len(self):
            raise Error("Invalid decoded batch index")
        var lo = 0
        var hi = len(self._groups) - 1
        while lo < hi:
            var mid = (lo + hi) // 2
            if self._groups[mid].end <= i:
                lo = mid + 1
            else:
                hi = mid
        return self._row(lo, i - (self._groups[lo - 1].end if lo else 0))

    def __iter__(ref[_] self) -> _DecodedRows[origin_of(self)]:
        return _DecodedRows(Pointer(to=self), 0, 0)


@fieldwise_init
struct _AlignmentRows[o: ImmOrigin](Movable):
    var batch: Pointer[AlignmentBatch, Self.o]
    var i: Int

    def __next__(mut self) raises StopIteration -> type_of(self.batch[]._at(0)):
        if self.i == len(self.batch[]):
            raise StopIteration()
        self.i += 1
        return self.batch[]._at(self.i - 1)


@fieldwise_init
struct _DecodedRows[o: ImmOrigin](Movable):
    var batch: Pointer[DecodedBatch, Self.o]
    var group: Int
    var i: Int

    def __next__(
        mut self,
    ) raises StopIteration -> type_of(self.batch[]._row(0, 0)):
        if self.group == len(self.batch[]._groups):
            raise StopIteration()
        var row = self.batch[]._row(self.group, self.i)
        self.i += 1
        if self.i == len(self.batch[]._groups[self.group].pool.index):
            self.group += 1
            self.i = 0
        return row


struct _Job(_Task):
    var input: Optional[AlignmentBatch]
    var output: _DecodedPool
    var error: Optional[ParseError]
    var charge: Int
    var first: Int

    def __init__(out self):
        self.input = None
        self.output = _DecodedPool()
        self.error = None
        self.charge = 0
        self.first = 0

    def run(mut self):
        var batch = self.input.take()
        for i in range(len(batch)):
            try:
                var row = batch._at(i)
                var layout = row._checked_layout()
                if self.charge > _BUDGET and not self.output.fits(
                    layout, row._references, row._data
                ):
                    raise Error("Decoded BAM row exceeds field pool capacity")
                self.output.append(row._data, row._references, layout)
            except e:
                var pos = (
                    batch._window[].storage.rows[batch._start + i].position
                )
                self.error = ParseError(String(e), self.first + i, 0, pos)
                return


struct _Batches[R: Reader, decoded: Bool](Movable):
    comptime Element = DecodedBatch if Self.decoded else AlignmentBatch
    var _src: BamReader[Self.R]
    var _header: ArcPointer[AlignmentHeader]
    var _limit: Int
    var _window: Optional[ArcPointer[_Window]]
    var _index: Int
    var _pending: Optional[ParseError]
    var _done: Bool
    var _cache: ArcPointer[_WindowCache]
    var _framer: _Framer
    var _plain: Optional[_Pool]
    var _jobs: List[_Job]
    var _ranges: _Ring
    var _charged: Int
    var _prefetch: Bool
    var _frame_done: Bool

    def __init__(out self, var src: BamReader[Self.R], limit: Int) raises:
        if limit < 1:
            raise Error("max_records must be positive")
        var workers = src._batch_workers
        var width = _field_slots(workers)
        self._plain = None
        self._jobs = List[_Job]()
        var base = 0
        comptime if conforms_to(Self.R, _BgzfSource):
            self._prefetch = src._buffer.source._batch_prefetch()
            base = _group_count(workers)
        else:
            self._prefetch = _can_prefetch(src._buffer.source)
            comptime if Self.decoded:
                self._plain = _Pool(width, workers)
        self._ranges = _Ring(base, width, 0, 0)
        comptime if Self.decoded:
            self._jobs.reserve(width)
            for _ in range(width):
                self._jobs.append(_Job())
        self._charged = 0
        self._frame_done = False
        self._cache = ArcPointer(_WindowCache())
        self._framer = _Framer(
            Int64(src._buffer.stream_position()), src._number, src._maximum
        )
        var header = AlignmentHeader()
        swap(header, src._header)
        self._header = ArcPointer(header^)
        self._src = src^
        self._limit = limit
        self._window = None
        self._index = 0
        self._pending = None
        self._done = False

    def header(ref[_] self) -> ref[self] AlignmentHeader:
        """Borrow the stream dictionary."""
        return self._header[]

    def missing_eof_marker(self) -> Bool where conforms_to(Self.R, _BgzfSource):
        """Check the final member only after clean exhaustion."""
        return self._done and self._src.missing_eof_marker()

    def _executor(mut self) -> _Handle:
        comptime if conforms_to(Self.R, _BgzfSource):
            return self._src._buffer.source._executor()
        else:
            return self._plain.value()._ptr()

    def _close(mut self):
        self._cache[].close()
        comptime if conforms_to(Self.R, _BgzfSource):
            self._src._buffer.source._close()
        elif Self.decoded:
            self._plain.value().close()

    def __deinit__(deinit self):
        # The worker queue borrows fixed slots in _jobs.
        self._close()

    def _read(mut self, mut data: List[Byte]) raises -> Bool:
        # Respect unread bytes after the header, seek or scalar traversal.
        ref buffer = self._src._buffer
        if len(buffer):
            # A caller-supplied initial capacity may exceed the signed
            # descriptor offset range. Bound the handoff like any raw read.
            data.clear()
            data.extend(buffer.take(min(len(buffer), _RAW)))
            return True
        comptime if conforms_to(Self.R, _BgzfSource):
            return buffer.source._batch_member(data)
        else:
            data.resize(_RAW, 0)
            var n = Int(read_into_span(buffer.source, Span(data), _RAW))
            data.resize(n, 0)
            return n > 0

    def _fill(mut self):
        while not self._window and not self._frame_done:
            try:
                if self._src._failed:
                    raise Error("BAM reader stopped after an earlier failure")
                var window = _Window(self._header.copy(), self._cache.copy())
                if not self._read(window.storage.data):
                    if len(self._framer.partial):
                        raise Error("Truncated BAM input")
                    self._frame_done = True
                    return
                try:
                    self._framer.frame(window)
                except e:
                    # Preserve complete rows preceding a bad word or body.
                    self._fail(String(e))
                if len(window.storage.rows):
                    self._window = ArcPointer(window^)
                    self._index = 0
            except e:
                self._fail(String(e))

    def _fail(mut self, var message: String):
        self._pending = ParseError(
            message, self._framer.number + 1, 0, self._framer.position
        )
        self._frame_done = True

    def _take(mut self, n: Int) -> AlignmentBatch:
        var begin = self._index
        self._index += n
        var window = self._window.take()
        if self._index < len(window[].storage.rows):
            self._window = window.copy()
        return AlignmentBatch(window^, begin, self._index)

    def _dispatch(mut self):
        while self._ranges.count < self._ranges.width:
            if self._ranges.count:
                if not self._prefetch or self._charged >= _BUDGET:
                    return
                if _ready(self._executor(), self._ranges.front()):
                    return
            self._fill()
            if not self._window:
                return
            ref w = self._window.value()[]
            var n, charge = w.range_size(
                self._index,
                self._limit,
                _BUDGET - self._charged,
                self._ranges.count == 0,
            )
            if not n:
                return
            var first = (
                self._framer.number - len(w.storage.rows) + self._index + 1
            )
            var batch = self._take(n)
            var k = self._ranges.next()
            var executor = self._executor()
            ref job = self._jobs[k - self._ranges.base]
            job.input = batch^
            job.first = first
            job.charge = charge
            self._charged += charge
            self._ranges.count += 1
            _submit(executor, k, job, False)

    def _collect(mut self) -> DecodedBatch:
        var batch = DecodedBatch()
        while self._ranges.count:
            var k = self._ranges.front()
            if len(batch):
                if len(batch) == self._limit or not _ready(self._executor(), k):
                    break
                if len(
                    self._jobs[k - self._ranges.base].output.index
                ) > self._limit - len(batch):
                    break
            else:
                _wait(self._executor(), k)
            self._ranges.pop()
            ref job = self._jobs[k - self._ranges.base]
            self._charged -= job.charge
            if len(job.output.index):
                var fields = _DecodedPool()
                swap(fields, job.output)
                batch._groups.append(
                    _Group(len(batch) + len(fields.index), fields^)
                )
            if job.error:
                self._pending = job.error.take()
                self._frame_done = True
                self._ranges.count = 0
                self._window = None
                self._close()
        return batch^

    def _some(self, var item: Self.Element) -> Optional[Self.Element]:
        return item^

    def next_batch(mut self) raises ParseError -> Optional[Self.Element]:
        """Deliver valid rows before any later framing or decoding error."""
        if self._done:
            return None
        comptime if Self.decoded:
            self._dispatch()
            var batch = self._collect()
            if len(batch):
                var result: Self.Element = batch^
                return self._some(result^)
        else:
            self._fill()
            if self._window:
                var n = min(
                    len(self._window.value()[].storage.rows) - self._index,
                    self._limit,
                )
                var result: Self.Element = self._take(n)
                return self._some(result^)
        self._done = True
        self._close()
        if self._pending:
            self._src._failed = True
            raise self._pending.take()
        return None

    def __iter__(mut self) -> _BatchIter[Self.R, Self.decoded, origin_of(self)]:
        return _BatchIter(Pointer(to=self))

    def __iter__(var self) -> Self:
        return self^

    def __next__(mut self) raises StopIteration -> Self.Element:
        try:
            if case .some(var batch) = self.next_batch():
                return batch^
        except e:
            _report_diagnostic(e)
        raise StopIteration()


@fieldwise_init
struct _BatchIter[R: Reader, decoded: Bool, o: MutOrigin](Movable):
    var stream: Pointer[_Batches[Self.R, Self.decoded], Self.o]

    def __next__(
        mut self,
    ) raises StopIteration -> _Batches[Self.R, Self.decoded].Element:
        return self.stream[].__next__()
