"""Consuming sequential BAM traversals over immutable input windows."""

from std.memory import ArcPointer
from blazeseq.alignment import AlignmentHeader, AlignmentView, BAM
from blazeseq.alignment.decoded import _DecodedPool, DecodedAlignmentView
from blazeseq.alignment.fields import _le32
from blazeseq.alignment.record import _Packed
from blazeseq.errors import ParseError, _report_diagnostic
from blazeseq.io import Reader, FileReader, MemoryReader
from blazeseq.io.readers import read_into_span
from blazeseq.io.bgzf import _BgzfSource, _Slot
from blazeseq.io._pool import _Pool, _Task
from .decode import _BamBounds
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


struct _Window(Movable):
    # At most the first row starts in an earlier member. Its allocation
    # includes the length word. All other bodies borrow the inflated block.
    var data: List[Byte]
    var split: List[Byte]
    var rows: List[_Body]
    var header: ArcPointer[AlignmentHeader]

    def __init__(
        out self, var data: List[Byte], var header: ArcPointer[AlignmentHeader]
    ):
        self.data = data^
        self.header = header^
        self.split = List[Byte]()
        self.rows = List[_Body]()

    def _data(
        self, i: Int
    ) -> Span[Byte, origin_of(self.data[0], self.split[0])]:
        ref body = self.rows[i]
        if body.start < 0:
            return Span(self.split)[4:]
        return Span(self.data)[Int(body.start) : Int(body.end)]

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
            _Packed[type_of(names).origin](self.rows[i].bounds, locations),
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

    def size(self, n: Int) raises -> Int:
        if n < 32 or n > 2147483647:
            raise Error("Invalid BAM record size")
        if n > self.maximum:
            raise Error("BAM field exceeds capacity")
        return n

    def frame(mut self, mut window: _Window) raises:
        var data = Span(window.data)
        var i = 0
        if len(self.partial):
            if len(self.partial) < 4:
                i = min(4 - len(self.partial), len(data))
                self.partial.extend(data[:i])
                if len(self.partial) < 4:
                    return
            var size = self.size(_le32(Span(self.partial), 0))
            var n = min(len(data) - i, 4 + size - len(self.partial))
            self.partial.extend(data[i : i + n])
            i += n
            if len(self.partial) < size + 4:
                return
            swap(self.partial, window.split)
            var bounds = _BamBounds.scan(Span(window.split)[4:])
            window.rows.append(_Body(self.position, -1, 0, bounds))
            self.position += Int64(size + 4)
            self.number += 1
        while i + 4 <= len(data):
            var size = self.size(_le32(data, i))
            var end = i + 4 + size
            if end > len(data):
                break
            var bounds = _BamBounds.scan(data[i + 4 : end])
            window.rows.append(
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
    # Slots in the first ring own a BGZF decoder. A slot in the second
    # ring receives an immutable range and writes its private field pool.
    var member: Optional[_Slot]
    var offset: Int
    var input: Optional[AlignmentBatch]
    var output: _DecodedPool
    var error: Optional[ParseError]
    var charge: Int
    var first: Int

    def __init__(out self):
        self.member = None
        self.offset = 0
        self.input = None
        self.output = _DecodedPool()
        self.error = None
        self.charge = 0
        self.first = 0

    def run(mut self):
        if self.member:
            self.member.value().inflate()
            return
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
                var pos = batch._window[].rows[batch._start + i].position
                self.error = ParseError(String(e), self.first + i, 0, pos)
                return


@fieldwise_init
struct _Ring(ImplicitlyCopyable):
    var base: Int
    var width: Int
    var head: Int
    var count: Int

    def next(self) -> Int:
        return self.base + (self.head + self.count) % self.width

    def front(self) -> Int:
        return self.base + self.head

    def pop(mut self):
        self.head = (self.head + 1) % self.width
        self.count -= 1


struct _Batches[R: Reader, decoded: Bool](Movable):
    comptime Element = DecodedBatch if Self.decoded else AlignmentBatch
    var _src: BamReader[Self.R]
    var _header: ArcPointer[AlignmentHeader]
    var _limit: Int
    var _window: Optional[ArcPointer[_Window]]
    var _index: Int
    var _pending: Optional[ParseError]
    var _done: Bool
    var _framer: _Framer
    var _pool: _Pool[_Job]
    var _members: _Ring
    var _ranges: _Ring
    var _charged: Int
    var _prefetch: Bool
    var _input_done: Bool
    var _frame_done: Bool
    var _last_empty: Bool
    var _input_error: String

    def __init__(out self, var src: BamReader[Self.R], limit: Int) raises:
        if limit < 1:
            raise Error("max_records must be positive")
        var workers = src._batch_workers
        var width = 1 if workers == 1 else 2 * workers
        var jobs = List[_Job]()
        var prefetch: Bool
        comptime if conforms_to(Self.R, _BgzfSource):
            prefetch = src._buffer.source._batch_prefetch()
            for _ in range(width):
                var job = _Job()
                job.member = _Slot(src.backend())
                jobs.append(job^)
        else:
            prefetch = Self.R == FileReader or Self.R == MemoryReader
            comptime if not Self.decoded:
                workers = 1
        self._members = _Ring(0, len(jobs), 0, 0)
        self._ranges = _Ring(len(jobs), width, 0, 0)
        comptime if Self.decoded:
            for _ in range(width):
                jobs.append(_Job())
        self._pool = _Pool[_Job](jobs^, workers)
        self._prefetch = prefetch
        self._charged = 0
        self._frame_done = False
        self._input_done = False
        self._input_error = String()
        comptime if conforms_to(Self.R, _BgzfSource):
            self._last_empty = (
                src._buffer.source.exhausted() and not src.missing_eof_marker()
            )
        else:
            self._last_empty = False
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
        return self._done and not self._src._failed and not self._last_empty

    def _admit(mut self) where conforms_to(Self.R, _BgzfSource):
        while (
            not self._input_done and self._members.count < self._members.width
        ):
            if self._members.count and not self._prefetch:
                return
            var i = self._members.next()
            try:
                ref job = self._pool.slot(i)
                var offset, state = self._src._buffer.source._batch_member(
                    job.member.value()
                )
                job.offset = offset
                if state == 0:
                    self._input_done = True
                    return
                self._members.count += 1
                if state == 2:
                    self._pool.submit(i, True)
            except e:
                self._input_error = String(e)
                if not self._input_error:
                    self._input_error = "BGZF input failure"
                self._input_done = True

    def _read(mut self) raises -> Optional[List[Byte]]:
        # Respect unread bytes after the header, seek or scalar traversal.
        ref buffer = self._src._buffer
        if len(buffer):
            # A caller-supplied initial capacity may exceed the signed
            # descriptor offset range. Bound the handoff like any raw read.
            return List(buffer.take(min(len(buffer), _RAW)))
        comptime if conforms_to(Self.R, _BgzfSource):
            while True:
                self._admit()
                if not self._members.count:
                    if self._input_error:
                        raise Error(self._input_error)
                    return None
                var i = self._members.front()
                self._pool.wait(i)
                self._members.pop()
                ref job = self._pool.slot(i)
                ref slot = job.member.value()
                if slot.error:
                    raise Error(
                        "BGZF at compressed byte ", job.offset, ": ", slot.error
                    )
                self._last_empty = slot.size == 0
                if self._last_empty:
                    continue
                var data = List[Byte]()
                swap(data, slot.output)
                data.resize(slot.size, 0)
                return data^
        else:
            var data = List[Byte](length=_RAW, fill=0)
            var n = Int(read_into_span(buffer.source, Span(data), _RAW))
            if not n:
                return None
            data.resize(n, 0)
            return data^

    def _fill(mut self):
        while not self._window and not self._frame_done:
            try:
                if self._src._failed:
                    raise Error("BAM reader stopped after an earlier failure")
                guard case .some(var data) = self._read() else:
                    if len(self._framer.partial):
                        raise Error("Truncated BAM input")
                    self._frame_done = True
                    return
                var window = _Window(data^, self._header.copy())
                try:
                    self._framer.frame(window)
                except e:
                    # Preserve complete rows preceding a bad word or body.
                    self._fail(String(e))
                if len(window.rows):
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
        if self._index < len(window[].rows):
            self._window = window.copy()
        return AlignmentBatch(window^, begin, self._index)

    def _dispatch(mut self):
        while self._ranges.count < self._ranges.width:
            if self._ranges.count:
                if not self._prefetch or self._charged >= _BUDGET:
                    return
                if self._pool.ready(self._ranges.front()):
                    return
            self._fill()
            if not self._window:
                return
            ref w = self._window.value()[]
            var n = min(len(w.rows) - self._index, self._limit)
            var charge = 0
            for j in range(n):
                var extra = w.estimate(self._index + j)
                if self._charged + charge + extra > _BUDGET:
                    if j == 0 and self._ranges.count:
                        return
                    n = max(1, j)
                    if j == 0:
                        charge = extra
                    break
                charge += extra
            var first = self._framer.number - len(w.rows) + self._index + 1
            var batch = self._take(n)
            var k = self._ranges.next()
            ref job = self._pool.slot(k)
            job.input = batch^
            job.first = first
            job.charge = charge
            self._charged += charge
            self._ranges.count += 1
            self._pool.submit(k, False)

    def _some(self, var item: Self.Element) -> Optional[Self.Element]:
        return item^

    def next_batch(mut self) raises ParseError -> Optional[Self.Element]:
        """Deliver valid rows before any later framing or decoding error."""
        if self._done:
            return None
        comptime if Self.decoded:
            self._dispatch()
            var batch = DecodedBatch()
            while self._ranges.count:
                var k = self._ranges.front()
                if len(batch):
                    if len(batch) == self._limit or not self._pool.ready(k):
                        break
                    if len(self._pool.slot(k).output.index) > self._limit - len(
                        batch
                    ):
                        break
                else:
                    self._pool.wait(k)
                self._ranges.pop()
                ref job = self._pool.slot(k)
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
                    self._pool.close()
            if len(batch):
                var result: Self.Element = batch^
                return self._some(result^)
        else:
            self._fill()
            if self._window:
                var n = min(
                    len(self._window.value()[].rows) - self._index, self._limit
                )
                var result: Self.Element = self._take(n)
                return self._some(result^)
        self._done = True
        self._pool.close()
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
