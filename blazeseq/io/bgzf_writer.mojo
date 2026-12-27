"""Bounded, ordered BGZF compression for alignment and index streams."""

from std.ffi import OwnedDLHandle
from ._pool import _Pool, _Task, _submit, _wait
from .bgzf_backend import _LIB
from .writers import WriterBackend, _complete

# Leave space for the BGZF wrapper and worst-case stored DEFLATE blocks.
comptime BLOCK = 65280


struct _Block(_Task):
    var lib: OwnedDLHandle
    var ctx: UInt
    var src: List[Byte]
    var dst: List[Byte]
    var size: Int

    def __init__(out self, level: Int) raises:
        var lib = OwnedDLHandle(_LIB)
        _ = lib.get_function[UInt]("libdeflate_gzip_compress")
        _ = lib.get_function[NoneType]("libdeflate_free_compressor")
        var ctx = lib.call["libdeflate_alloc_compressor", UInt, Int32](
            Int32(level)
        )
        if not ctx:
            raise Error("Could not allocate BGZF compressor")
        self.ctx = ctx
        self.lib = lib^
        self.src = List[Byte](capacity=BLOCK)
        self.dst = List[Byte](length=65536, fill=0)
        self.size = 0

    def __deinit__(deinit self):
        self.lib.call["libdeflate_free_compressor", NoneType, UInt](self.ctx)

    def run(mut self):
        # Replace the ten-byte gzip header with an eighteen-byte BGZF header.
        var src = self.src.unsafe_ptr()
        var dst = self.dst.unsafe_ptr().unsafe_offset(8)
        var n = Int(
            self.lib.call[
                "libdeflate_gzip_compress",
                UInt,
                UInt,
                type_of(src),
                UInt,
                type_of(dst),
                UInt,
            ](self.ctx, src, UInt(len(self.src)), dst, UInt(65528))
        )
        self.size = 0
        if n:
            self.size = n + 8
            var header: Array[Byte, 16] = [
                31,
                139,
                8,
                4,
                0,
                0,
                0,
                0,
                0,
                255,
                6,
                0,
                66,
                67,
                2,
                0,
            ]
            for i in range(16):
                self.dst[i] = header[i]
            self.dst[16] = Byte(self.size - 1)
            self.dst[17] = Byte((self.size - 1) >> 8)


struct BgzfEncoder[S: WriterBackend](WriterBackend):
    """Overlap compression with serialization using a bounded ring of blocks."""

    var sink: Self.S
    var blocks: List[_Block]
    var pool: _Pool
    var head: Int
    var used: Int
    var written: Int
    var starts: List[Int]

    def __init__(
        out self, var sink: Self.S, *, workers: Int = 1, level: Int = 6
    ) raises:
        if workers < 1 or workers > 64 or level < 0 or level > 12:
            raise Error("Expected 1..64 workers and compression level 0..12")
        self.sink = sink^
        var slots = 1 if workers == 1 else 2 * (workers - 1)
        self.pool = _Pool(slots, workers)
        self.head = 0
        self.blocks = List[_Block](capacity=slots)
        for _ in range(slots):
            self.blocks.append(_Block(level))
        self.used = 0
        self.written = 0
        self.starts = List[Int]()

    def __deinit__(deinit self):
        # Borrow the whole owner through the join. Mojo can destroy unused
        # fields at their last use, even on entry to a destructor.
        self._stop()

    def _stop(mut self):
        self.pool.close()
        self.blocks.clear()

    def write_once(mut self, data: Span[Byte, _]) raises -> Int:
        var slots = len(self.blocks)
        var i = (self.head + self.used // BLOCK) % slots
        var n = min(len(data), BLOCK - self.used % BLOCK)
        self.blocks[i].src.extend(data[:n])
        self.used += n
        if self.used % BLOCK == 0:
            # The list stays fixed after initialization. Only the free tail
            # slot is writable until _wait returns ownership of the head.
            if slots == 1:
                self.blocks[i].run()
            else:
                _submit(self.pool._ptr(), i, self.blocks[i], False)
            if self.used == slots * BLOCK:
                self.starts.clear()
                self._emit()
                self.starts.append(self.written)
        return n

    def _emit(mut self) raises:
        var i = self.head
        _wait(self.pool._ptr(), i)
        ref block = self.blocks[i]
        if not block.size:
            self.pool.close()
            raise Error("BGZF compression failed")
        self.starts.append(self.written)
        try:
            _complete(self.sink, Span(block.dst)[: block.size], self.written)
        except err:
            self.pool.close()
            raise err^
        self.used -= len(block.src)
        block.src.clear()
        self.head = (i + 1) % len(self.blocks)

    def drain(mut self) raises:
        if not self.used:
            return
        if self.used % BLOCK:
            self.blocks[
                (self.head + self.used // BLOCK) % len(self.blocks)
            ].run()
        self.starts.clear()
        while self.used:
            self._emit()
        self.starts.append(self.written)

    def flush(mut self) raises:
        self.drain()
        self.sink.flush()

    def close(mut self) raises:
        self.drain()
        self.pool.close()
        var eof: Array[Byte, 28] = [
            31,
            139,
            8,
            4,
            0,
            0,
            0,
            0,
            0,
            255,
            6,
            0,
            66,
            67,
            2,
            0,
            27,
            0,
            3,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
        ]
        _complete(self.sink, Span(eof), self.written)
        self.sink.close()
