"""Bounded two-slot upload of complete, length-prefixed BAM records."""
from std.sys import CompilationTarget

from max.gpu.host import DeviceContext, DeviceEvent, HostBuffer, DeviceBuffer
from blazeseq.io.readers import read_into_span
from blazeseq.CONSTS import MAX_CAPACITY
from ._framing import Scratch
from blazeseq.io._bgzf_window import _WindowInflater, _File, _WindowSink
from blazeseq.io.bgzf_backend import BgzfBackend
from blazeseq.alignment.header import AlignmentHeader
from blazeseq.errors import _report_diagnostic
from blazeseq.io.bgzf import _BgzfSource
from blazeseq.io.readers import Readable
from .batch import BamBatch, _Batches
from .device import DeviceBamBatch, StagedBamBatch, _Spare


struct _Slot(Movable):
    var storage: Optional[StagedBamBatch]
    var done: DeviceEvent
    var inflight: Bool
    var rows: Int
    var size: Int

    def __init__(out self, ctx: DeviceContext) raises:
        self.storage = None
        self.done = ctx.create_event()
        self.inflight = False
        self.rows = 0
        self.size = 0

    def wait(mut self) raises:
        if self.inflight:
            self.done.synchronize()
            self.inflight = False

    def prepare(
        mut self, ctx: DeviceContext, limit: Int, rows: Int, first: Int
    ) raises:
        # Keep room for the first row and both endpoints. Subsequent rows
        # cost at least 36 encoded bytes plus one eight-byte offset.
        if first + 16 > limit:
            raise Error(
                "BAM record requires ",
                first + 16,
                " pinned bytes, slot has ",
                limit,
                ". Call increase_pinned_limit() with at least twice "
                "the required slot size and retry on this cursor.",
            )
        var count = min(rows, 1 + (limit - first - 16) // 44)
        var bytes = limit - (count + 1) * 8
        if self.storage:
            ref old = self.storage.value()
            if (
                len(old.data) >= first
                and len(old.offsets) >= 1 + (count + 1) // 2
            ):
                return
        self.storage = None
        var data = ctx.enqueue_create_host_buffer[.uint8](bytes)
        var offsets = ctx.enqueue_create_host_buffer[.int64](count + 1)
        self.storage = StagedBamBatch(data^, offsets^)

    def append(mut self, mut batch: BamBatch) -> Bool:
        ref host = self.storage.value()
        var available = len(host.data) - self.size
        var room = len(host.offsets) - 1 - self.rows
        if not room:
            return False
        var part = BamBatch(
            batch._window.copy(),
            batch._start,
            min(batch._end, batch._start + room),
        )
        if part.encoded_size() > available:
            var low = part._start
            var high = part._end
            while low + 1 < high:
                part._end = low + (high - low) // 2
                if part.encoded_size() <= available:
                    low = part._end
                else:
                    high = part._end
            if low == part._start:
                return False
            part._end = low
        var size = part.encoded_size()
        part._copy_into(
            host.data.as_span()[self.size :],
            host.offsets.as_span()[self.rows :],
            self.size,
            size,
        )
        self.rows += len(part)
        self.size += size
        batch._start = part._end
        return self.rows < len(host.offsets) - 1 and not len(batch)

    def upload(mut self, ctx: DeviceContext, dst: DeviceBamBatch) raises:
        ref host = self.storage.value()
        var stream = ctx.stream()
        try:
            ctx.enqueue_copy(
                dst.data.create_sub_buffer[.uint8](0, self.size),
                host.data.create_sub_buffer[.uint8](0, self.size),
            )
            ctx.enqueue_copy(
                dst.offsets.create_sub_buffer[.int64](0, self.rows + 1),
                host.offsets.create_sub_buffer[.int64](0, self.rows + 1),
            )
            stream.record_event(self.done)
            self.inflight = True
        except err:
            stream.synchronize()
            raise err^


struct _Upload(Movable, _WindowSink):
    var ctx: DeviceContext.Unknown
    var src: HostBuffer[.uint8]
    var dst: DeviceBuffer[.uint8]
    var sent: Int
    var error: Optional[Error]

    def __init__(
        out self,
        ctx: DeviceContext,
        src: HostBuffer[.uint8],
        dst: DeviceBuffer[.uint8],
    ):
        self.ctx = ctx.copy().into_unknown_target()
        self.src = src.copy()
        self.dst = dst.copy()
        self.sent = 0
        self.error = None

    def publish(mut self, end: Int):
        if end - self.sent >= 1024 * 1024:
            self.flush(end)

    def flush(mut self, end: Int):
        # Do not unwind while decompression jobs borrow the pinned window.
        if self.error or self.sent == end:
            return
        try:
            self.ctx.enqueue_copy(
                self.dst.create_sub_buffer[.uint8](self.sent, end - self.sent),
                self.src.create_sub_buffer[.uint8](self.sent, end - self.sent),
            )
            self.sent = end
        except err:
            self.error = err^


struct _GpuWindows(Movable):
    var buffers: List[HostBuffer[.uint8]]
    var scratch: Optional[Scratch]
    var size: Int
    var eof: Bool
    var deferred: Optional[Error]
    var estimate: Int
    var inflater: _WindowInflater

    def __init__(out self):
        self.buffers = List[HostBuffer[.uint8]]()
        self.scratch = None
        self.size = 0
        self.eof = False
        self.deferred = None
        self.estimate = 0
        self.inflater = _WindowInflater()

    def prepare(mut self, ctx: DeviceContext, cap: Int, index: Int) raises:
        if len(self.buffers) and len(self.buffers[index]) == cap:
            return
        # A larger budget can be requested while a partial record is pending.
        var tail = List[Byte]()
        if self.size:
            tail.extend(self.buffers[index].as_span()[: self.size])
        self.buffers.clear()
        self.scratch = None
        for _ in range(2):
            self.buffers.append(ctx.enqueue_create_host_buffer[.uint8](cap))
        self.scratch = Scratch(ctx, cap)
        ctx.synchronize()
        if self.size:
            self.buffers[index].as_span()[: self.size].copy_from(Span(tail))

    def fill[
        R: Readable
    ](
        mut self,
        mut src: _Batches[R, False],
        index: Int,
        target: Int,
        mut sink: _Upload,
    ):
        ref buffer = src._src._buffer
        var data = self.buffers[index].as_span()
        try:
            while self.size < target and not self.eof:
                var room = target - self.size
                if len(buffer):
                    var n = min(room, len(buffer))
                    data[self.size : self.size + n].copy_from(buffer.take(n))
                    self.size += n
                else:
                    comptime if R == _File:
                        ref file = rebind[_File](buffer.source)
                        if (
                            file._prefetch
                            and file.backend() == BgzfBackend.libdeflate
                            and (len(self.inflater.jobs) or room >= 1024 * 1024)
                        ):
                            self.inflater.read(
                                file, data[:target], self.size, sink
                            )
                            self.eof = file._finished
                            return
                    var got = Int(
                        read_into_span(buffer.source, data, room, self.size)
                    )
                    self.size += got
                    self.eof = got == 0
                    sink.publish(self.size)
        except err:
            self.eof = True
            self.deferred = err^


struct BamDeviceBatches[
    R: Readable, target: CompilationTarget = DeviceContext.Unknown.target
](Movable):
    """Upload successive BAM batches on one device context.

    The total pinned budget is shared between two staging slots. If a
    row needs 700 KiB per slot, a 1 MiB total is too small. When memory
    permits, call `stream.increase_pinned_limit(2 * 1024 * 1024)` and
    retry `stream.next_batch()` on the same cursor. The row stays pending.
    This retry applies to capacity errors only.
    With GPU framing enabled, allow extra space for framing metadata.
    """

    var _src: _Batches[Self.R, False]
    var _ctx: DeviceContext[Self.target]
    var _slots: List[_Slot]
    var _index: Int
    var _limit: Int
    var _max_rows: Int
    var _pending: Optional[BamBatch]
    var _terminal: Optional[Error]
    var _ready: Bool
    var _gpu: Optional[_GpuWindows]

    def __init__(
        out self,
        var src: _Batches[Self.R, False],
        ctx: DeviceContext[Self.target],
        limit: Int,
        rows: Int,
        gpu_framing: Bool = False,
    ) raises:
        """Bind a BAM batch source to the device context and staging limits.
        Use BamReader.device_batches() to create this stream.
        """
        if limit < 2 or rows < 1:
            raise Error(
                "Invalid BAM staging limits. "
                "Use a positive batch size and at least two pinned bytes."
            )
        self._gpu = None
        if gpu_framing:
            self._gpu = _GpuWindows()
        self._src = src^
        self._ctx = ctx.copy()
        self._slots = [_Slot(ctx), _Slot(ctx)]
        self._index = 0
        self._limit = limit
        self._max_rows = rows
        self._pending = None
        self._terminal = None
        self._ready = False

    def __deinit__(deinit self):
        """Wait for outstanding staging transfers before releasing their
        buffers. Handle asynchronous failures explicitly on the device
        context.
        """
        for i in range(2):
            try:
                self._slots[i].wait()
            except:
                pass

    def header(ref[_] self) -> ref[self] AlignmentHeader:
        """Borrow the input header for resolving numeric reference IDs."""
        return self._src.header()

    def missing_eof_marker(self) -> Bool where conforms_to(Self.R, _BgzfSource):
        """Report clean exhaustion without a terminal empty BGZF member. Check
        after reading to EOF. False earlier cannot confirm a terminator. Decode
        errors propagate separately.
        """
        return self._src.missing_eof_marker()

    def increase_pinned_limit(mut self, pinned_bytes: Int) raises:
        """Set a strictly larger total pinned byte limit. Pass the new total, not
        the increment. Retry the pending row on this same cursor.
        """
        if pinned_bytes <= self._limit:
            raise Error(
                "Expected a larger pinned byte limit. "
                "Pass the new total in bytes, not the increment."
            )
        self._limit = pinned_bytes

    def _fill(mut self) raises -> Bool:
        if self._ready:
            return True
        if self._terminal:
            raise self._terminal.value().copy()
        ref slot = self._slots[self._index]
        try:
            slot.wait()
        except err:
            self._terminal = err^
            raise self._terminal.value().copy()
        slot.rows = 0
        slot.size = 0
        while True:
            if not self._pending:
                try:
                    self._pending = self._src.next_batch()
                except err:
                    self._terminal = Error(String(err))
                    break
                if not self._pending:
                    break
            ref batch = self._pending.value()
            if not slot.rows:
                slot.prepare(
                    self._ctx,
                    self._limit // 2,
                    self._max_rows,
                    len(batch._at(0)._data) + 4,
                )
            var more = slot.append(batch)
            if not len(batch):
                self._pending = None
            if not more:
                break
        if slot.rows:
            self._ready = True
            return True
        if self._terminal:
            raise self._terminal.value().copy()
        return False

    def _deliver(mut self, mut dst: DeviceBamBatch) raises:
        ref slot = self._slots[self._index]
        try:
            slot.upload(self._ctx, dst)
        except err:
            # One column may already have been overwritten by a failed DMA.
            dst.num_bytes = 0
            dst.num_records = 0
            self._terminal = err^
            self._ready = False
            raise self._terminal.value().copy()
        dst.num_records = slot.rows
        dst.num_bytes = slot.size
        self._ready = False
        self._index = 1 - self._index

    def _allocate(self) raises -> DeviceBamBatch:
        ref slot = self._slots[self._index]
        var data = self._ctx.enqueue_create_buffer[.uint8](slot.size)
        var ends = self._ctx.enqueue_create_buffer[.int64](slot.rows + 1)
        return DeviceBamBatch(data^, ends^)

    def _frame_device(mut self, mut dst: DeviceBamBatch) raises -> Bool:
        if self._terminal:
            raise self._terminal.value().copy()
        if self._src._src._failed:
            raise Error("BAM reader stopped after an earlier failure")
        var ctx = self._ctx.copy()
        var refs = self.header().reference_count()
        ref gpu = self._gpu.value()
        # The three result words share the pinned budget with both windows.
        var cap = min(MAX_CAPACITY + 4, (self._limit - 24) // 2)
        if cap < 36:
            raise Error(
                "Insufficient pinned bytes for GPU framing. "
                "Set a total budget of at least 96 bytes for two windows."
            )
        gpu.prepare(ctx, cap, self._index)
        # Bound over-read for small row limits. Grow only when the first
        # record cannot fit in this initial target.
        var goal = min(cap, min(self._max_rows, cap) * 512)
        if gpu.estimate:
            goal = min(cap, gpu.estimate)
        goal = max(goal, gpu.size)
        # Disjoint ranges let host decompression overlap the previous copy.
        # Only the three framing result words must be ready before returning.
        while True:
            var upload = _Upload(ctx, gpu.buffers[self._index], dst.data)
            # Check for EOF before changing caller-owned storage.
            gpu.fill(self._src, self._index, 1, upload)
            if not gpu.size:
                if gpu.deferred:
                    raise gpu.deferred.value().copy()
                self._src._done = True
                return False
            if gpu.eof:
                goal = gpu.size
            if len(dst.data) < goal:
                dst.data = ctx.enqueue_create_buffer[.uint8](goal)
            if len(dst.offsets) <= goal // 36:
                dst.offsets = ctx.enqueue_create_buffer[.int64](goal // 36 + 1)
            upload.dst = dst.data.copy()
            gpu.fill(self._src, self._index, goal, upload)
            var n = gpu.size
            try:
                upload.flush(n)
                if upload.error:
                    raise upload.error.value().copy()
                gpu.scratch.value().enqueue[False, True](
                    ctx,
                    dst,
                    n,
                    refs,
                    maximum=self._src._src._maximum,
                    limit=self._max_rows,
                )
                ctx.synchronize()
            except err:
                self._terminal = err^
                ctx.synchronize()
                raise self._terminal.value().copy()
            ref scratch = gpu.scratch.value()
            var rows = Int(scratch.host[0])
            var used = Int(scratch.host[1])
            if scratch.host[2] < 0:
                self._terminal = Error(
                    "Invalid BAM record size, capacity or layout"
                )
                if not rows:
                    raise self._terminal.value().copy()
            if rows:
                dst.num_records = rows
                dst.num_bytes = used
                # Learn the byte budget at a row cutoff to avoid repeatedly
                # uploading a large suffix on dense inputs.
                if rows == self._max_rows:
                    gpu.estimate = used + used // 64 + 36
                elif gpu.estimate and rows < self._max_rows // 2:
                    gpu.estimate = min(cap, 2 * goal)
                gpu.size = n - used
                if gpu.size:
                    var previous = gpu.buffers[self._index].copy()
                    var tail = previous.as_span()[used:n]
                    gpu.buffers[1 - self._index].as_span()[
                        : gpu.size
                    ].copy_from(tail)
                self._index = 1 - self._index
                return True
            if gpu.deferred:
                raise gpu.deferred.value().copy()
            if gpu.eof:
                raise Error("Truncated BAM input")
            if n == cap:
                raise Error(
                    "BAM record requires more pinned bytes. "
                    "Call increase_pinned_limit() and retry on this cursor."
                )
            goal = min(cap, n * 2)

    def next_batch(mut self) raises -> Optional[DeviceBamBatch]:
        """Return an independently owned device batch or None at clean EOF. Use
        `read_into()` to reuse buffers when prior results are no longer needed.
        """
        if self._gpu:
            var batch = DeviceBamBatch(
                self._ctx.enqueue_create_buffer[.uint8](1),
                self._ctx.enqueue_create_buffer[.int64](1),
            )
            if self._frame_device(batch):
                return DeviceBamBatch(
                    batch.data.create_sub_buffer[.uint8](0, batch.num_bytes),
                    batch.offsets.create_sub_buffer[.int64](
                        0, batch.num_records + 1
                    ),
                )
            return None
        if not self._fill():
            return None
        var dst = self._allocate()
        self._deliver(dst)
        return dst^

    def read_into(mut self, mut dst: DeviceBamBatch) raises -> Bool:
        """Reuse storage after prior uses on the same stream. Use num_bytes
        and num_records for active lengths. EOF and input errors preserve dst.
        GPU framing alternates two buffer pairs to isolate speculative writes.
        Discard the destination after a device transfer failure.
        """
        if self._gpu:
            # A truncated tail can be detected only after uploading it. Keep
            # the previous pair alive and untouched until framing succeeds.
            if not dst._spare:
                dst._spare = _Spare(
                    self._ctx.enqueue_create_buffer[.uint8](1),
                    self._ctx.enqueue_create_buffer[.int64](1),
                )
            ref spare = dst._spare.value()
            var candidate = DeviceBamBatch(
                spare.data.copy(), spare.offsets.copy()
            )
            if not self._frame_device(candidate):
                return False
            swap(dst.data, candidate.data)
            swap(dst.offsets, candidate.offsets)
            dst.num_bytes = candidate.num_bytes
            dst.num_records = candidate.num_records
            swap(spare.data, candidate.data)
            swap(spare.offsets, candidate.offsets)
            return True
        if not self._fill():
            return False
        ref slot = self._slots[self._index]
        # Grow columns independently. A smaller payload with more rows
        # should not cause the data allocation to shrink and grow again.
        if len(dst.data) < slot.size or len(dst.offsets) <= slot.rows:
            ref host = slot.storage.value()
            var data = dst.data.copy()
            var offsets = dst.offsets.copy()
            if len(data) < slot.size:
                var n = min(len(host.data), max(slot.size, 2 * len(data)))
                data = self._ctx.enqueue_create_buffer[.uint8](n)
            if len(offsets) <= slot.rows:
                var n = min(
                    len(host.offsets), max(slot.rows + 1, 2 * len(offsets))
                )
                offsets = self._ctx.enqueue_create_buffer[.int64](n)
            dst = DeviceBamBatch(data^, offsets^)
        self._deliver(dst)
        return True

    def __iter__(var self) -> Self:
        """Consume this stream to iterate over successive device batches."""
        return self^

    def __next__(mut self) raises StopIteration -> DeviceBamBatch:
        """Yield an uploaded batch. Iteration stops at EOF or after reporting an
        error. Use `next_batch()` for explicit error handling and capacity
        retries.
        """
        try:
            if case .some(var batch) = self.next_batch():
                return batch^
        except err:
            _report_diagnostic(err)
        raise StopIteration()
