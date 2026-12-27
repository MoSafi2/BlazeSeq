"""Bounded two-slot upload of complete, length-prefixed BAM records."""

from max.gpu.host import DeviceContext, DeviceEvent
from blazeseq.alignment.header import AlignmentHeader
from blazeseq.errors import _report_diagnostic
from blazeseq.io.bgzf import _BgzfSource
from blazeseq.io.readers import Reader
from .batch import AlignmentBatch, _Batches
from .device import DeviceBamBatch, StagedBamBatch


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

    def append(mut self, mut batch: AlignmentBatch) -> Bool:
        ref host = self.storage.value()
        var available = len(host.data) - self.size
        var room = len(host.offsets) - 1 - self.rows
        if not room:
            return False
        var part = AlignmentBatch(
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


struct BamDeviceBatches[R: Reader](Movable):
    """Single-pass device uploads. Use the same context for downstream work."""

    var _src: _Batches[Self.R, False]
    var _ctx: DeviceContext.Unknown
    var _slots: List[_Slot]
    var _index: Int
    var _limit: Int
    var _max_rows: Int
    var _pending: Optional[AlignmentBatch]
    var _terminal: Optional[Error]
    var _ready: Bool

    def __init__(
        out self,
        var src: _Batches[Self.R, False],
        ctx: DeviceContext,
        limit: Int,
        rows: Int,
    ) raises:
        if limit < 2 or rows < 1:
            raise Error("Invalid BAM staging limits")
        self._src = src^
        self._ctx = ctx.copy().into_unknown_target()
        self._slots = [_Slot(ctx), _Slot(ctx)]
        self._index = 0
        self._limit = limit
        self._max_rows = rows
        self._pending = None
        self._terminal = None
        self._ready = False

    def __deinit__(deinit self):
        for i in range(2):
            try:
                self._slots[i].wait()
            except:
                pass

    def header(ref[_] self) -> ref[self] AlignmentHeader:
        return self._src.header()

    def missing_eof_marker(self) -> Bool where conforms_to(Self.R, _BgzfSource):
        return self._src.missing_eof_marker()

    def increase_pinned_limit(mut self, pinned_bytes: Int) raises:
        """Retry an oversized pending row on this adapter after increasing the budget.
        """
        if pinned_bytes <= self._limit:
            raise Error("Expected a larger pinned byte limit")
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

    def next_batch(mut self) raises -> Optional[DeviceBamBatch]:
        """Return independent device storage, or None at clean EOF."""
        if not self._fill():
            return None
        var dst = self._allocate()
        self._deliver(dst)
        return dst^

    def read_into(mut self, mut dst: DeviceBamBatch) raises -> Bool:
        """Reuse storage after prior uses on the same stream. Use num_bytes
        and num_records for active lengths. Buffer capacities may be larger.
        """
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
        return self^

    def __next__(mut self) raises StopIteration -> DeviceBamBatch:
        try:
            if case .some(var batch) = self.next_batch():
                return batch^
        except err:
            _report_diagnostic(err)
        raise StopIteration()
