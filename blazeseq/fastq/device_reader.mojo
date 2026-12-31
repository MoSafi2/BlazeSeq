"""A borrowed FASTQ source feeding two stream-ordered pinned slots."""

from blazeseq.errors import _report_diagnostic
from max.gpu.host import DeviceContext
from blazeseq.fastq.device import _Layout, _Buffers
from blazeseq.fastq.staging import _Slot, _sum
from blazeseq.fastq.scan import RecordOffsets
from blazeseq.fastq.record import Validator, _from_record
from blazeseq.fastq.packed import Encoding, _INVALID_BASE, _valid_dna
from blazeseq.fastq.sources import BufferedSource
from blazeseq.fastq.quality_schema import QualitySchema
from blazeseq.errors import FastxErrorCode
from blazeseq.io.readers import Readable


struct DeviceBatches[B: _Layout, R: Readable, o: MutOrigin](Movable):
    """Upload successive FASTQ batches on one device context.

    The total pinned budget is shared between two staging slots. If a
    row needs 700 KiB per slot, a 1 MiB total is too small. When memory
    permits, call `stream.increase_pinned_limit(2 * 1024 * 1024)` and
    retry `stream.next_batch()` on the same cursor. The row stays pending.
    This retry applies to capacity errors only.
    """

    var _src: Pointer[BufferedSource[Self.R], Self.o]
    var _ctx: DeviceContext.Unknown
    var _slots: List[_Slot[Self.B]]
    var _index: Int
    var _limit: Int
    var _max_rows: Int
    var _validator: Validator
    var _scratch: List[Byte]
    var _pending: Optional[RecordOffsets]
    var _ready: Bool
    var _deferred: Optional[Error]
    var _terminal: Optional[Error]

    def __init__(
        out self,
        src: Pointer[BufferedSource[Self.R], Self.o],
        ctx: DeviceContext,
        limit: Int,
        rows: Int,
        schema: QualitySchema,
        ascii: Bool,
        quality: Bool,
    ) raises:
        """Bind a FASTQ source, device context, batching limits and
        validation policy. Prefer FastqReader.device_batches().
        """
        comptime assert (
            Self.B.encoding >= 0 and Self.B.encoding <= 2
        ), "Invalid DNA encoding"
        if limit < 2 or rows < 1:
            raise Error(
                "Expected positive batch size and at least two pinned bytes"
            )
        self._src = src
        self._ctx = ctx.copy().into_unknown_target()
        self._slots = [_Slot[Self.B](ctx), _Slot[Self.B](ctx)]
        self._index = 0
        self._limit = limit
        self._max_rows = rows
        self._validator = Validator(ascii, quality, schema)
        self._scratch = List[Byte]()
        self._pending = None
        self._ready = False
        self._deferred = None
        self._terminal = None

    def __deinit__(deinit self):
        """Wait for outstanding staging transfers before releasing their
        buffers. Handle asynchronous failures explicitly on the device
        context.
        """
        # Only wait for our uploads, never for later caller work.
        for i in range(2):
            try:
                self._slots[i].wait()
            except:
                # A destructor cannot propagate asynchronous stream errors.
                pass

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

    def _row(mut self) raises -> Bool:
        var slot = Pointer(to=self._slots[self._index])
        if not self._pending:
            self._pending = self._src[].scan()
        if not self._pending:
            return False
        var offsets = self._pending.value()
        var row = _from_record(
            self._src[].reader.view()[: offsets.record_end],
            offsets.seq_start,
            offsets.qual_start,
            offsets._bases,
            self._validator.quality_schema.OFFSET,
            self._validator.quality_schema.is_solexa,
        )
        var code = self._validator._validate(row)
        if code != FastxErrorCode.OK:
            raise self._src[].error(code.message())
        comptime if Self.B.encoding != Encoding.raw:
            if not _valid_dna[Self.B.encoding](row._sequence_bytes()):
                raise self._src[].error(_INVALID_BASE)
        var bases = _sum(slot[].bases, len(row))
        var names = _sum(
            slot[].names, len(row._id_bytes())
        ) if Self.B.has_ids else 0
        var limit = self._limit // 2
        try:
            if not slot[].reserve(self._ctx, limit, bases, names):
                if not slot[].rows:
                    raise Error(
                        "Record ",
                        self._src[].number + 1,
                        " requires ",
                        slot[].required(1, bases, names),
                        " pinned bytes, slot has ",
                        limit,
                        ". Call increase_pinned_limit() with at least twice "
                        "the required slot size and retry on this cursor.",
                    )
                return False
        except err:
            self._deferred = err^
            return False
        slot[].insert(row, self._scratch)
        _ = self._src[].reader.consume(offsets.record_end + 1)
        self._src[].number += 1
        self._pending = None
        return True

    def _fill(mut self) raises -> Bool:
        if self._ready:
            return True
        if self._terminal:
            raise self._terminal.value().copy()
        if self._deferred:
            raise self._deferred.take()
        var slot = Pointer(to=self._slots[self._index])
        try:
            slot[].wait()
        except err:
            self._terminal = err^
            raise self._terminal.value().copy()
        slot[].rows = 0
        slot[].bases = 0
        slot[].names = 0
        self._scratch.clear()
        try:
            while (
                self._slots[self._index].rows < self._max_rows and self._row()
            ):
                pass
        except err:
            self._src[].failed = True
            self._terminal = err^
        slot = Pointer(to=self._slots[self._index])
        if slot[].rows:
            slot[].pack(self._scratch)
            self._ready = True
            return True
        if self._terminal:
            raise self._terminal.value().copy()
        if self._deferred:
            raise self._deferred.take()
        return False

    def _deliver(
        mut self, var columns: _Buffers[Self.B.encoding], budget: Int
    ) raises -> Self.B:
        var slot = Pointer(to=self._slots[self._index])
        slot[].prepare(self._ctx, columns, budget)
        self._ready = False
        try:
            slot[].upload(self._ctx, columns)
        except err:
            self._terminal = err^
            raise self._terminal.value().copy()
        self._index = 1 - self._index
        return Self.B(
            columns^,
            slot[].rows,
            slot[].bases,
            slot[].names,
            self._validator.quality_schema.OFFSET,
            self._validator.quality_schema.is_solexa,
        )

    def next_batch(mut self) raises -> Optional[Self.B]:
        """Return an independently owned device batch or None at clean EOF. Use
        `read_into()` to reuse buffers when prior results are no longer needed.
        """
        if not self._fill():
            return None
        return self._deliver(
            _Buffers[Self.B.encoding](), Int(self._ctx.get_memory_info()[0])
        )

    def read_into(mut self, mut dst: Self.B) raises -> Bool:
        """Refill the supplied device batch, reusing its buffers where possible.

        Finish prior uses of dst before calling. Return False at clean EOF.
        Input and transfer errors propagate. Use `next_batch()` to keep
        earlier batches alive.

        ```mojo
        from blazeseq import FastqReader, Seq, Encoding
        from max.gpu.host import DeviceContext

        var reader = FastqReader("reads.fq")
        with DeviceContext() as ctx:
            var stream = reader.device_batches[Seq[Encoding.raw]](ctx)
            if case .some(var batch) = stream.next_batch():
                print(len(batch))
                while stream.read_into(batch):
                    print(len(batch))
            ctx.synchronize()
        ```

        Wait for any work still using the previous contents before reusing the
        destination on another stream.
        """
        if not self._fill():
            return False
        dst = self._deliver(dst._buffers(), Int(self._ctx.get_memory_info()[0]))
        return True

    def __iter__(var self) -> Self:
        """Consume this stream to iterate over successive device batches."""
        return self^

    def __next__(mut self) raises StopIteration -> Self.B:
        """Yield an uploaded batch. Iteration stops at EOF or after reporting an
        error. Use `next_batch()` for explicit error handling and capacity
        retries.
        """
        try:
            var batch = self.next_batch()
            if batch:
                return batch.take()
        except err:
            _report_diagnostic(err)
        raise StopIteration()
