"""Serial streaming gzip output over a synchronous byte backend."""

from std.ffi import OwnedDLHandle
from std.memory.alloc import alloc, Layout, ManagedAllocation
from std.sys import size_of
from std.sys.info import CompilationTarget
from blazeseq.io.inflate import Z
from blazeseq.io.writers import WriterBackend, _complete

comptime _NO_FLUSH = 0
comptime _SYNC_FLUSH = 2
comptime _FINISH = 4


def _validate_level(level: Optional[Int]) raises:
    if level and (level.value() < 0 or level.value() > 9):
        raise Error("Gzip level must be between 0 and 9")


struct GzipEncoder[S: WriterBackend](WriterBackend):
    """Compress bytes into a downstream backend. Use inside BufferedWriter."""

    var _dst: Self.S
    var _lib: OwnedDLHandle
    var _state: ManagedAllocation[Z]
    var _scratch: List[Byte]
    var _failure: Optional[Error]
    var _closed: Bool

    def __init__(
        out self, var destination: Self.S, *, level: Optional[Int] = None
    ) raises:
        """Take ownership of the output sink. Omit the compression level to use
        the gzip default. Finish the stream before consuming the output.
        """
        _validate_level(level)
        self._dst = destination^
        self._scratch = List[Byte](fill=0, length=65536)
        self._failure = None
        self._closed = False
        comptime assert size_of[Z]() == 112
        comptime if CompilationTarget.is_linux():
            self._lib = OwnedDLHandle("libz.so.1", flags=2 | 8)
        else:
            self._lib = OwnedDLHandle("libz.dylib")
        # zlib retains a back-pointer to z_stream across encoder moves.
        self._state = alloc(Layout[Z](length=1)).into_managed()
        var p = self._state.unsafe_ptr()
        p.unsafe_write(Z())
        var version = self._lib.call["zlibVersion", UInt]()
        # DEFLATE, windowBits=15+16 for gzip, default memory and strategy.
        var rc = self._lib.call[
            "deflateInit2_",
            Int32,
            type_of(p),
            Int32,
            Int32,
            Int32,
            Int32,
            Int32,
            UInt,
            Int32,
        ](
            p,
            Int32(level.or_else(-1)),
            Int32(8),
            Int32(31),
            Int32(8),
            Int32(0),
            version,
            Int32(size_of[Z]()),
        )
        if rc != 0:
            raise Error("Gzip initialization failed ", rc)

    def __deinit__(deinit self):
        """Release compressor resources. Call close() explicitly to report
        output failures.
        """
        # Resource release only. Never write a trailer from a destructor.
        var p = self._state.unsafe_ptr()
        _ = self._lib.call["deflateEnd", Int32, type_of(p)](p)

    def _check(self) raises:
        if self._failure:
            raise self._failure.value().copy()
        if self._closed:
            raise Error("Gzip encoder is closed")

    def _pump(mut self, data: Span[Byte, _], action: Int) raises:
        var p = self._state.unsafe_ptr()
        var offset = 0
        var compressed = 0
        while True:
            var count = min(len(data) - offset, 4294967295)
            if count:
                p[].src = UInt(Int(data.unsafe_ptr().unsafe_offset(offset)))
            p[].left = UInt32(count)
            p[].dst = UInt(Int(self._scratch.unsafe_ptr()))
            p[].space = UInt32(len(self._scratch))
            var rc = self._lib.call["deflate", Int32, type_of(p), Int32](
                p, Int32(action)
            )
            p[].src = 0
            p[].dst = 0
            var produced = len(self._scratch) - Int(p[].space)
            var consumed = count - Int(p[].left)
            # Z_BUF_ERROR is possible on an already synchronized stream
            # or an extra drain following an exact output-buffer fill.
            if rc != 0 and rc != 1 and rc != -5:
                raise Error("Gzip compression failed ", rc)
            _complete(self._dst, self._scratch[:produced], compressed)
            offset += consumed
            if rc == 1:
                return
            if action != _FINISH and offset == len(data) and p[].space != 0:
                return
            if consumed == 0 and produced == 0:
                raise Error("Gzip encoder made no progress")

    def write_once(mut self, data: Span[Byte, _]) raises -> Int:
        """Return source bytes consumed, independent of compressed size."""
        self._check()
        try:
            if len(data):
                self._pump(data, _NO_FLUSH)
            return len(data)
        except err:
            self._failure = err^
            raise self._failure.value().copy()

    def flush(mut self) raises:
        """Make input so far decodable without ending the gzip member."""
        self._check()
        try:
            self._pump("".as_bytes(), _SYNC_FLUSH)
            self._dst.flush()
        except err:
            self._failure = err^
            raise self._failure.value().copy()

    def close(mut self) raises:
        """Write the trailer and close the destination on healthy scope exit."""
        self._check()
        self._closed = True
        try:
            self._pump("".as_bytes(), _FINISH)
            self._dst.close()
        except err:
            self._failure = err^
            raise self._failure.value().copy()
