"""Bounded, ordered BGZF compression for alignment and index streams."""

from std.ffi import OwnedDLHandle
from ._pool import _Pool, _Task, _submit, _wait
from .bgzf_backend import _LIB
from .writers import WriterBackend, _complete

# Leave space for the BGZF wrapper and worst-case stored DEFLATE blocks.
comptime BLOCK = 65280
"""Maximum uncompressed payload per BGZF block in bytes."""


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
    """Destination for completed blocks in input order."""
    var blocks: List[_Block]
    """Reusable block buffers awaiting compression or output."""
    var pool: _Pool
    """Workers used to compress queued blocks."""
    var head: Int
    """Slot containing the oldest pending block."""
    var used: Int
    """Uncompressed bytes currently queued."""
    var written: Int
    """Number of compressed bytes emitted so far."""
    var starts: List[Int]
    """Compressed block offsets recorded for indexing."""

    def __init__(
        out self, var sink: Self.S, *, workers: Int = 1, level: Int = 6
    ) raises:
        """Take ownership of the sink. Choose 1 through 64 workers and a
        compression level from 0 through 12.
        """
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
        """Release compressor resources. Call close() explicitly to report
        output failures.
        """
        # Borrow the whole owner through the join. Mojo can destroy unused
        # fields at their last use, even on entry to a destructor.
        self._stop()

    def _stop(mut self):
        self.pool.close()
        self.blocks.clear()

    def write_once(mut self, data: Span[Byte, _]) raises -> Int:
        """Accept up to the remaining space in a block and return the byte
        count. Retry with any unconsumed suffix.
        """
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
        """Emit pending blocks in order and leave the stream open. Call `close()`
        to write the terminal EOF marker.
        """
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
        """Drain pending blocks and flush the underlying sink."""
        self.drain()
        self.sink.flush()

    def close(mut self) raises:
        """Finish pending blocks, stop workers and write the BGZF EOF marker."""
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
