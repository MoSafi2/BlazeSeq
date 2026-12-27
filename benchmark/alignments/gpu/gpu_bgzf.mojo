"""Benchmark-only drop-in encoder for the alignment writer's BGZF stream."""
from std.ffi import external_call
from blazeseq.io.bgzf_writer import BLOCK
from blazeseq.io.writers import WriterBackend, _complete

comptime BytesPtr = Pointer[Byte, MutUntrackedOrigin]
comptime IndexPtr = Pointer[UInt32, MutUntrackedOrigin]


struct BgzfEncoder[S: WriterBackend](WriterBackend):
    var sink: Self.S
    var ctx: Int
    var capacity: Int
    var used: Int
    var pending: Int
    var slot: Int
    var written: Int
    var starts: List[Int]

    def __init__(
        out self, var sink: Self.S, *, workers: Int, level: Int
    ) raises:
        # In this benchmark only, workers selects the number of blocks
        # per batch in groups of 16, level selects the nvCOMP algorithm.
        var ctx = external_call["bg_open", Int, Int, Int](workers * 16, level)
        if not ctx:
            raise Error("Could not initialize GPU BGZF")
        self.ctx = ctx
        self.sink = sink^
        self.capacity = workers * 16 * BLOCK
        self.used = 0
        self.pending = 0
        self.slot = 0
        self.written = 0
        self.starts = List[Int]()

    def __deinit__(deinit self):
        external_call["bg_destroy", NoneType, Int](self.ctx)

    def _emit(mut self) raises:
        var count = (self.pending + BLOCK - 1) // BLOCK
        var ok = external_call["bg_finish", Int, Int, Int](
            self.ctx, count
        )
        if not ok:
            raise Error("GPU compression failed")
        var result = external_call["bg_result", BytesPtr, Int](self.ctx)
        var offsets = external_call["bg_index", IndexPtr, Int](self.ctx)
        for i in range(count):
            self.starts.append(self.written + Int(offsets[unsafe_offset=i]))
        var data = Span(unsafe_ptr=result, length=Int(offsets[unsafe_offset=count]))
        _complete(self.sink, data, self.written)
        self.used -= self.pending
        self.pending = 0

    def _submit(mut self) raises:
        if not external_call["bg_submit", Int, Int, Int, Int](
            self.ctx, self.slot, self.used
        ):
            raise Error("GPU batch submission failed")
        self.pending = self.used
        self.slot = 1 - self.slot

    def write_once(mut self, data: Span[Byte, _]) raises -> Int:
        var filled = self.used - self.pending
        var n = min(len(data), self.capacity - filled)
        var ptr = external_call["bg_input", BytesPtr, Int](self.ctx)
        var dst = Span(
            unsafe_ptr=ptr.unsafe_offset(self.slot * self.capacity + filled),
            length=n,
        )
        dst.copy_from(data[:n])
        self.used += n
        if filled + n == self.capacity:
            if self.pending:
                self.starts.clear()
                self._emit()
                self.starts.append(self.written)
            self._submit()
        return n

    def flush(mut self) raises:
        self.starts.clear()
        if self.pending:
            self._emit()
        if self.used:
            self._submit()
            self._emit()
        self.starts.append(self.written)
        self.sink.flush()

    def close(mut self) raises:
        self.flush()
        var eof: Array[Byte, 28] = [
            31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0,
            27, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        ]
        _complete(self.sink, Span(eof), self.written)
        self.sink.close()
