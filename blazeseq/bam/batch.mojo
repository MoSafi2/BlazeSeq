"""Consuming sequential BAM traversals over immutable input windows."""

from std.ffi import external_call
from std.memory import ArcPointer, OwnedPointer

from blazeseq.alignment import AlignmentHeader
from blazeseq.alignment.decoded import DecodedAlignmentBatch, _DecodedPool
from blazeseq.alignment.fields import _le32
from blazeseq.errors import ParseError, _report_diagnostic
from blazeseq.io import Readable
from blazeseq.io._pool import (
    _Handle,
    _Opaque,
    _Pool,
    _Task,
    _check,
    _field_slots,
    _ready,
    _submit,
    _wait,
)
from blazeseq.io.bgzf import _BgzfSource, _LIMIT, _group_count
from blazeseq.io.readers import _can_prefetch, read_into_span

from max.gpu.host import DeviceContext
from .device import DeviceBamBatch, StagedBamBatch
from .decode import _BamBounds, _body_size
from .reader import BamReader
from .record import BamView

# Soft limit on speculative field work. An oversized row runs alone.
comptime _BUDGET = 64 * 1024 * 1024

comptime _RAW = 256 * 1024

# A cache miss allocates normally. A retained window never blocks progress.
comptime _CACHE_SLOTS = 16


@fieldwise_init
struct BamBatch(Movable, Sized):
    """Retain native BAM rows without unpacking their fields.

    A retained batch survives subsequent reads but keeps its backing window
    alive, even for a small slice. Copy an individual row with `to_record()`
    to release the window sooner. Use `decoded_batches()` for fully checked,
    unpacked fields.
    """

    var _window: ArcPointer[_Window]
    var _start: Int
    var _end: Int

    def __getitem__(self, i: Int) raises -> type_of(self._at(0)):
        """Borrow a zero-based encoded row. Call `to_record()` to keep it
        independently of this batch.
        """
        if i < 0 or i >= len(self):
            raise Error("Invalid alignment batch index")
        return self._at(i)

    def __iter__(ref[_] self) -> _AlignmentRows[origin_of(self)]:
        """Iterate over borrowed rows in input order."""
        return _AlignmentRows(Pointer(to=self), 0)

    def __len__(self) -> Int:
        """Count alignment records in the batch."""
        return self._end - self._start

    def slice(self, start: Int, count: Int) raises -> Self:
        """Retain a zero-based range without copying. Even a small slice can keep
        the entire backing window alive.
        """
        if (
            start < 0
            or count < 0
            or start > len(self)
            or count > len(self) - start
        ):
            raise Error("Invalid BAM batch range")
        var begin = self._start + start
        return Self(self._window.copy(), begin, begin + count)

    def to_device(self, ctx: DeviceContext) raises -> DeviceBamBatch:
        """Synchronously stage and upload this range. Use device_batches for streaming.
        """
        return StagedBamBatch(self, ctx).to_device(ctx)

    def decode(self) raises -> DecodedAlignmentBatch:
        """Validate and materialize independent logical fields."""
        var result = DecodedAlignmentBatch()
        self.decode_into(result)
        return result^

    def decode_into(self, mut dst: DecodedAlignmentBatch) raises:
        """Decode into a reusable pool. After an error it contains only the
        successfully decoded prefix of this batch.
        """
        dst.clear()
        for row in self:
            dst._decode(row)

    def encoded_size(self) -> Int:
        """Return the size of all records including their BAM length words."""
        if not len(self):
            return 0
        ref storage = self._window[].storage
        ref last = storage.rows[self._end - 1]
        if last.start < 0:
            return len(storage.split)
        return (
            Int(last.position - storage.rows[self._start].position)
            + Int(last.end)
            - Int(last.start)
            + 4
        )

    def copy_encoded_into[
        d: MutOrigin, o: MutOrigin
    ](self, data: Span[Byte, d], offsets: Span[Int64, o]) raises:
        """Copy native BAM records into caller-owned storage.

        Supply encoded_size() bytes and len(self) + 1 offsets. Offsets start
        at zero and end at encoded_size(). Capacity errors leave both spans
        untouched. This preserves the reader's deferred validation.
        """
        var size = self.encoded_size()
        if len(data) < size or len(offsets) <= len(self):
            raise Error("Insufficient BAM batch capacity")
        self._copy_into(data, offsets, 0, size)

    def _copy_into[
        d: MutOrigin, o: MutOrigin
    ](
        self,
        data: Span[Byte, d],
        offsets: Span[Int64, o],
        base_offset: Int,
        size: Int,
    ):
        offsets[len(self)] = Int64(base_offset + size)
        if not len(self):
            return
        ref storage = self._window[].storage
        var first = self._start
        var base = storage.rows[first].position - Int64(base_offset)
        for i in range(len(self)):
            offsets[i] = storage.rows[first + i].position - base
        # The first row alone can span input windows. The rest are contiguous.
        var copied = 0
        if storage.rows[first].start < 0:
            copied = len(storage.split)
            data[:copied].copy_from(Span(storage.split))
            first += 1
        if first < self._end:
            var begin = Int(storage.rows[first].start) - 4
            var end = Int(storage.rows[self._end - 1].end)
            data[copied:size].copy_from(Span(storage.data)[begin:end])

    def _append[
        o: ImmOrigin, h: ImmOrigin
    ](mut self, row: BamView[o, h]) raises ParseError:
        # Indexed hits can be discontiguous. Materialize a packed window.
        ref storage = self._window[].storage
        var data = row._data
        var start = len(storage.data)
        if start + 4 + len(data) > 2147483647:
            raise ParseError("BAM batch exceeds offset range")
        for shift in range(0, 32, 8):
            storage.data.append(Byte(len(data) >> shift))
        storage.data.extend(data)
        storage.rows.append(
            _Body(
                Int64(start),
                Int32(start + 4),
                Int32(len(storage.data)),
                row._layout,
            )
        )
        self._end += 1

    def _at(self, i: Int) -> type_of(self._window[].row(0)):
        return self._window[].row(self._start + i)


@fieldwise_init
struct _Body(ImplicitlyCopyable):
    var position: Int64
    var start: Int32
    var end: Int32
    var bounds: _BamBounds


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

    def __deinit__(deinit self):
        _check(
            external_call["pthread_mutex_destroy", Int32](
                Pointer(to=self._p[].mutex)
            )
        )
        # Mojo frees a field after its last use, and _p points into this one.
        _ = self._owner^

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

    def row(
        self, i: Int
    ) -> BamView[
        type_of(self._data(0)).origin,
        origin_of(self.header[]._bytes[0], self.header[]._locations[0]),
    ]:
        var names, locations = self.header[]._dictionary()
        return BamView[type_of(self._data(0)).origin, type_of(names).origin](
            self._data(i),
            self.storage.rows[i].bounds,
            locations,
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

    def _data(
        self, i: Int
    ) -> Span[Byte, origin_of(self.storage.data[0], self.storage.split[0])]:
        ref body = self.storage.rows[i]
        if body.start < 0:
            return Span(self.storage.split)[4:]
        return Span(self.storage.data)[Int(body.start) : Int(body.end)]


@fieldwise_init
struct _AlignmentRows[o: ImmOrigin](Movable):
    var batch: Pointer[BamBatch, Self.o]
    var i: Int

    def __next__(mut self) raises StopIteration -> type_of(self.batch[]._at(0)):
        """Return the next borrowed row or raise StopIteration at the end."""
        if self.i == len(self.batch[]):
            raise StopIteration()
        self.i += 1
        return self.batch[]._at(self.i - 1)


struct _Job(_Task):
    var input: Optional[BamBatch]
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
        ref window = batch._window[]
        var names, locations = window.header[]._dictionary()
        for i in range(len(batch)):
            var j = batch._start + i
            try:
                var data = window._data(j)
                var row = BamView[type_of(data).origin, type_of(names).origin](
                    data, window.storage.rows[j].bounds, locations, names
                )
                var layout = row._checked_layout()
                if self.charge > _BUDGET and not self.output.fits(
                    layout, names, data
                ):
                    raise Error("Decoded BAM row exceeds field pool capacity")
                self.output.append(data, names, layout)
            except e:
                var pos = window.storage.rows[j].position
                self.error = ParseError(String(e), self.first + i, 0, pos)
                return


struct _Batches[R: Readable, decoded: Bool](Movable):
    # Compile-time members
    comptime Element = DecodedAlignmentBatch if Self.decoded else BamBatch

    # Fields
    var _src: BamReader[Self.R]
    var _header: ArcPointer[AlignmentHeader]
    var _limit: Int
    var _window: Optional[ArcPointer[_Window]]
    var _index: Int
    var _pending: Optional[ParseError]
    var _done: Bool
    var _cache: ArcPointer[_WindowCache]
    var _position: Int64
    var _partial: List[Byte]
    var _plain: Optional[_Pool]
    var _jobs: List[_Job]
    # Jobs use local indices. Executor slots follow any BGZF input groups.
    var _job_base: Int
    var _head: Int
    var _queued: Int
    var _charged: Int
    var _prefetch: Bool
    var _frame_done: Bool

    # Lifecycle methods
    def __init__(out self, var src: BamReader[Self.R], limit: Int) raises:
        if limit < 1:
            raise Error("max_records must be positive")
        var workers = src._batch_workers
        var width = _field_slots(workers)
        self._plain = None
        self._jobs = List[_Job]()
        comptime if conforms_to(Self.R, _BgzfSource):
            self._prefetch = src._buffer.source._batch_prefetch()
            self._job_base = _group_count(workers)
        else:
            self._job_base = 0
            self._prefetch = _can_prefetch(src._buffer.source)
            comptime if Self.decoded:
                self._plain = _Pool(width, workers)
        self._head = 0
        self._queued = 0
        comptime if Self.decoded:
            self._jobs.reserve(width)
            for _ in range(width):
                self._jobs.append(_Job())
        self._charged = 0
        self._frame_done = False
        self._cache = ArcPointer(_WindowCache())
        self._position = Int64(src._buffer.stream_position())
        self._partial = List[Byte]()
        var header = AlignmentHeader()
        swap(header, src._header)
        self._header = ArcPointer(header^)
        self._src = src^
        self._limit = limit
        self._window = None
        self._index = 0
        self._pending = None
        self._done = False

    def __deinit__(deinit self):
        # The worker queue borrows fixed slots in _jobs.
        self._close()

    # Operators
    def __iter__(mut self) -> _BatchIter[Self.R, Self.decoded, origin_of(self)]:
        """Iterate from the current cursor position."""
        return _BatchIter(Pointer(to=self))

    def __iter__(var self) -> Self:
        """Iterate from the current cursor position."""
        return self^

    def __next__(mut self) raises StopIteration -> Self.Element:
        """Yield a batch or stop at EOF. Iteration reports errors and stops. Call
        `next_batch()` to handle errors yourself.
        """
        try:
            if case .some(var batch) = self.next_batch():
                return batch^
        except e:
            _report_diagnostic(e)
        raise StopIteration()

    # Public methods
    def header(ref[_] self) -> ref[self] AlignmentHeader:
        """Borrow the stream dictionary."""
        return self._header[]

    def missing_eof_marker(self) -> Bool where conforms_to(Self.R, _BgzfSource):
        """Check the final member only after clean exhaustion."""
        return self._done and self._src.missing_eof_marker()

    def next_batch(mut self) raises ParseError -> Optional[Self.Element]:
        """Return the next batch or None at clean EOF. If a later row fails,
        process the valid prefix and call again to receive the error.
        """
        if self._done:
            return None
        comptime if Self.decoded:
            self._dispatch()
            var batch = self._collect()
            if len(batch):
                var result: Self.Element = batch^
                return Optional[Self.Element](result^)
        else:
            self._fill()
            if self._window:
                var n = min(
                    len(self._window.value()[].storage.rows) - self._index,
                    self._limit,
                )
                var result: Self.Element = self._take(n)
                return Optional[Self.Element](result^)
        self._done = True
        self._close()
        if self._pending:
            self._src._failed = True
            raise self._pending.take()
        return None

    # Private helpers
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

    def _frame(mut self, mut window: _Window) raises:
        var data = Span(window.storage.data)
        var i = 0
        if len(self._partial):
            if len(self._partial) < 4:
                i = min(4 - len(self._partial), len(data))
                self._partial.extend(data[:i])
                if len(self._partial) < 4:
                    return
            var size = _body_size(
                _le32(Span(self._partial), 0), self._src._maximum
            )
            var n = min(len(data) - i, 4 + size - len(self._partial))
            self._partial.extend(data[i : i + n])
            i += n
            if len(self._partial) < size + 4:
                return
            swap(self._partial, window.storage.split)
            var bounds = _BamBounds.scan(Span(window.storage.split)[4:])
            window.storage.rows.append(_Body(self._position, -1, 0, bounds))
            self._position += Int64(size + 4)
            self._src._number += 1
        while i + 4 <= len(data):
            var size = _body_size(_le32(data, i), self._src._maximum)
            var end = i + 4 + size
            if end > len(data):
                break
            var bounds = _BamBounds.scan(data[i + 4 : end])
            window.storage.rows.append(
                _Body(self._position, Int32(i + 4), Int32(end), bounds)
            )
            self._position += Int64(size + 4)
            self._src._number += 1
            i = end
        if i < len(data):
            self._partial.extend(data[i:])

    def _fill(mut self):
        while not self._window and not self._frame_done:
            try:
                if self._src._failed:
                    raise Error("BAM reader stopped after an earlier failure")
                var window = _Window(self._header.copy(), self._cache.copy())
                if not self._read(window.storage.data):
                    if len(self._partial):
                        raise Error("Truncated BAM input")
                    self._frame_done = True
                    return
                try:
                    self._frame(window)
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
            message, self._src._number + 1, 0, self._position
        )
        self._frame_done = True

    def _take(mut self, n: Int) -> BamBatch:
        var begin = self._index
        self._index += n
        var window = self._window.take()
        if self._index < len(window[].storage.rows):
            self._window = window.copy()
        return BamBatch(window^, begin, self._index)

    def _dispatch(mut self):
        while self._queued < len(self._jobs):
            if self._queued:
                if not self._prefetch or self._charged >= _BUDGET:
                    return
                if _ready(self._executor(), self._job_base + self._head):
                    return
            self._fill()
            if not self._window:
                return
            ref w = self._window.value()[]
            var n, charge = w.range_size(
                self._index,
                self._limit,
                _BUDGET - self._charged,
                self._queued == 0,
            )
            if not n:
                return
            var first = (
                self._src._number - len(w.storage.rows) + self._index + 1
            )
            var batch = self._take(n)
            var tail = (self._head + self._queued) % len(self._jobs)
            var executor = self._executor()
            ref job = self._jobs[tail]
            job.input = batch^
            job.first = first
            job.charge = charge
            self._charged += charge
            self._queued += 1
            _submit(executor, self._job_base + tail, job, False)

    def _collect(mut self) -> DecodedAlignmentBatch:
        var batch = DecodedAlignmentBatch()
        while self._queued:
            var k = self._job_base + self._head
            if len(batch):
                if len(batch) == self._limit or not _ready(self._executor(), k):
                    break
                if len(self._jobs[self._head].output) > self._limit - len(
                    batch
                ):
                    break
            else:
                _wait(self._executor(), k)
            ref job = self._jobs[self._head]
            self._head = (self._head + 1) % len(self._jobs)
            self._queued -= 1
            self._charged -= job.charge
            if len(job.output):
                var fields = _DecodedPool()
                swap(fields, job.output)
                fields.end = len(batch) + len(fields)
                batch._groups.append(fields^)
            if job.error:
                self._pending = job.error.take()
                self._frame_done = True
                self._queued = 0
                self._window = None
                self._close()
        return batch^


@fieldwise_init
struct _BatchIter[R: Readable, decoded: Bool, o: MutOrigin](Movable):
    var stream: Pointer[_Batches[Self.R, Self.decoded], Self.o]

    def __next__(
        mut self,
    ) raises StopIteration -> _Batches[Self.R, Self.decoded].Element:
        """Yield a batch or stop at EOF. Iteration reports errors and stops. Call
        `next_batch()` to handle errors yourself.
        """
        return self.stream[].__next__()
