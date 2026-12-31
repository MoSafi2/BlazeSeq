# Mojo Zlib binding is copied from ´ish´ https://github.com/BioRadOpenSource/ish/tree/main
"""
Mojo bindings for zlib.

Note that `GZFile` will auto detect compression. If the file is not compressed
it pass through to a normal reader that is quite fast when paired with a
`BufferedReader`.

"""

from std.builtin.rebind import downcast
from std.memory import unsafe_memset_zero, Pointer, unsafe_memcpy
from std.ffi import OwnedDLHandle, c_char
from std.sys.info import CompilationTarget
from std.pathlib import Path
from std.collections.string import String, chr


# Constants for zlib return codes
comptime Z_OK = 0
"""Zlib operation succeeded."""
comptime Z_STREAM_END = 1
"""Zlib reached the end of the compressed member."""
comptime Z_NEED_DICT = 2
"""Decompression requires a preset dictionary."""
comptime Z_ERRNO = -1
"""Underlying system call failed."""
comptime Z_STREAM_ERROR = -2
"""Invalid zlib stream state or parameter."""
comptime Z_DATA_ERROR = -3
"""Invalid compressed input."""
comptime Z_MEM_ERROR = -4
"""Zlib could not allocate memory."""
comptime Z_BUF_ERROR = -5
"""No progress possible with the current buffers."""
comptime Z_VERSION_ERROR = -6
"""Incompatible zlib version."""

# Type aliases for C types using modern Pointer API.
# These pointers refer to externally managed C memory; we model that
# explicitly with MutUntrackedOrigin so the types are concrete.
comptime c_void_ptr = Pointer[mut=False, UInt8, MutUntrackedOrigin]
"""Untracked pointer to externally managed native storage."""
comptime c_char_ptr = Pointer[mut=False, c_char, MutUntrackedOrigin]
"""Untracked pointer to C character data."""
comptime c_uint = UInt32
"""Unsigned 32-bit integer used by the zlib interface."""
comptime c_int = Int32
"""Signed 32-bit integer used by the zlib interface."""


from std.memory import MaybeUninit

comptime Destination[needs_init: Bool] = Byte if needs_init else MaybeUninit[
    Byte
]
"""Select initialized bytes or uninitialized slots according to the reader’s
requirements.
"""


from blazeseq.io.inflate import Engine


from blazeseq.io.parallel import Parallel


trait ByteSink:
    """Destination for incremental reader output. Implementations track
    available space and commit bytes as they are written.
    """
    def parallel(mut self, mut stream: Parallel) raises:
        """Receive a chunk from the parallel decoder within the remaining byte
        capacity. A chunk may leave space unused.
        """
        ...

    def inflate(
        mut self, mut stream: Engine, src: Span[Byte, _]
    ) raises -> Tuple[Int, Bool]:
        """Decompress into available space and report consumed input and
        whether the member ended.
        """
        ...

    comptime initialized: Bool
    """Whether destination slots already contain initialized bytes."""

    def remaining(self) -> Int:
        """Count bytes that can still be written to this sink."""
        ...

    def append(mut self, value: Byte) raises:
        """Append one byte. Ensure at least one byte of capacity remains before
        calling.
        """
        ...

    def extend(mut self, src: Span[Byte, _]) raises:
        """Copy the entire span in order. Ensure the remaining capacity covers its
        byte length.
        """
        ...

    def generate(mut self, n: Int, f: Some[def(Int) -> Byte]) raises:
        """Append n bytes using indices 0 through n - 1. Keep n between zero and
        the remaining byte capacity.
        """
        ...

    def read_from(mut self, h: FileHandle) raises:
        """Fill available space directly from a file handle."""
        ...

    def decompress(mut self, mut stream: GZFile) raises:
        """Receive decoded gzip bytes up to the remaining capacity. Count output
        bytes independently of compressed input consumed.
        """
        ...


trait Tellable:
    """Report the next logical position in the source's own coordinate system.
    """

    comptime Position: Deinitable & Copyable
    """Coordinate type understood by this source."""

    def tell(self) raises -> Self.Position:
        """Return the location of the next byte in the source’s own
        coordinate system.
        """
        ...


trait Seekable(Tellable):
    """Restore a position returned by tell() on the same stream."""

    def seek(mut self, position: Self.Position) raises:
        """Restore a position previously obtained from this stream."""
        ...


comptime _can_seek[R: AnyType, P: AnyType] = (
    conforms_to(R, Seekable) and downcast[R, Seekable].Position == P
)
comptime _can_tell[R: AnyType, P: AnyType] = (
    conforms_to(R, Tellable) and downcast[R, Tellable].Position == P
)


trait Reader(Deinitable, Movable):
    """Supply bytes to a sink. A read that produces no bytes signals EOF.
    Propagate input failures to the caller.
    """
    def exhausted(self) -> Bool:
        """True only if no further bytes can be delivered without probing."""
        return False

    comptime requires_init: Bool
    """Whether the destination must contain initialized bytes before a read."""

    def read_into(mut self, mut dst: Some[ByteSink]) raises:
        """Append available input to the destination. At EOF no bytes are
        added.
        """
        ...


@fieldwise_init
struct _Tail[init: Bool, o: MutOrigin](ByteSink, Movable):
    comptime initialized = Self.init
    var _dst: Span[Destination[Self.init], Self.o]
    var _written: Int

    @inline(.always)
    def remaining(self) -> Int:
        return len(self._dst) - self._written

    @inline(.always)
    def append(mut self, value: Byte) raises:
        self.generate(1, lambda (i: Int) -> Byte: value)

    @inline(.always)
    def generate(mut self, n: Int, f: Some[def(Int) -> Byte]) raises:
        if n < 0 or n > self.remaining():
            raise Error("capacity")
        var chunk = self._dst[self._written : self._written + n]
        comptime if Self.init:
            var bytes = rebind[Span[Byte, Self.o]](chunk)
            for i in range(n):
                bytes[i] = f(i)
        else:
            _ = rebind[Span[MaybeUninit[Byte], Self.o]](chunk).unsafe_init_with(
                f
            )
        self._written += n

    @inline(.always)
    def extend(mut self, src: Span[Byte, _]) raises:
        var n = len(src)
        if n > self.remaining():
            raise Error("capacity")
        var chunk = self._dst[self._written : self._written + n]
        comptime if Self.init:
            rebind[Span[Byte, Self.o]](chunk).copy_from(src)
        else:
            _ = rebind[Span[MaybeUninit[Byte], Self.o]](
                chunk
            ).unsafe_init_copy_from(src)
        self._written += n

    @inline(.always)
    def read_from(mut self, h: FileHandle) raises:
        comptime assert Self.init, "FileHandle needs initialized storage"
        var n = h.read(
            buffer=rebind[Span[Byte, Self.o]](self._dst)[self._written :]
        )
        if n < 0 or n > self.remaining():
            raise Error("count")
        self._written += n

    @inline(.always)
    def decompress(mut self, mut stream: GZFile) raises:
        var n = stream._read_bytes(self._dst[self._written :])
        if n < 0 or n > self.remaining():
            raise Error("count")
        self._written += n

    def inflate(
        mut self, mut stream: Engine, src: Span[Byte, _]
    ) raises -> Tuple[Int, Bool]:
        var (used, n, ended) = stream.step(src, self._dst[self._written :])
        if n < 0 or n > self.remaining():
            raise Error("count")
        self._written += n
        return (used, ended)

    def parallel(mut self, mut stream: Parallel) raises:
        self._written += stream.read(self._dst[self._written :])


def read_into_span[
    o: MutOrigin
](
    mut reader: Some[Reader], buf: Span[Byte, o], amt: Int, pos: Int = 0
) raises -> UInt64:
    """Read into a bounded subrange of caller-initialized memory."""
    if pos < 0 or pos > len(buf):
        raise Error("Position is outside the buffer")
    if amt < 0:
        raise Error("The amount to be read should be positive")
    if amt > len(buf) - pos:
        raise Error(
            "Number of elements to read is bigger than the available space in"
            " the buffer"
        )
    if not amt:
        return 0
    var sink = _Tail[True, o](buf[pos : pos + amt], 0)
    reader.read_into(sink)
    return UInt64(sink._written)


struct FileReader(Movable, Reader, Seekable):
    """Reader that reads from a file on disk. Use with `FastqReader` for .fastq files.

    Example:
        ```mojo
        from blazeseq import FileReader, FastqReader
        from std.pathlib import Path
        var r = FileReader(Path("data.fastq"))
        var parser = FastqReader[FileReader](r^, "generic")
        for record in parser.records():
            _ = record.id()
        ```
    """

    var handle: FileHandle
    """File supplying the input bytes."""

    comptime Position = Int
    """Byte offset type for file seeks."""

    def tell(self) raises -> Int:
        """Return the descriptor position in bytes. Pipes cannot report it."""
        return Int(self.handle.seek(0, 1))

    def seek(mut self, offset: Int) raises:
        """Move to an absolute byte offset, including EOF."""
        var previous = self.tell()
        if offset < 0 or UInt64(offset) > self.handle.seek(0, 2):
            _ = self.handle.seek(previous)
            raise Error("Offset beyond EOF")
        _ = self.handle.seek(offset)

    def __init__(out self, path: Path) raises:
        """Open a file for reading.

        Args:
            path: Path to the file (e.g. Path("data.fastq")).

        Raises:
            Error: If the file cannot be opened.
        """
        self.handle = open(path, "r")

    @inline(.always)
    def read_bytes(mut self, amt: Int = -1) raises -> List[Byte]:
        """Read up to amt bytes (or all if amt < 0) as a list of bytes."""
        return self.handle.read_bytes(amt)

    comptime requires_init = True
    """Whether the destination must contain initialized bytes before a read."""

    def read_into(mut self, mut dst: Some[ByteSink]) raises:
        """Append available input to the destination. At EOF no bytes are
        added.
        """
        dst.read_from(self.handle)


struct MemoryReader(Movable, Reader, Seekable):
    """Reader that reads from an in-memory buffer.

    Use for testing, benchmarking (without disk I/O), or when FASTQ data is
    already in memory. Implements the same Reader trait as FileReader and GZFile.
    """

    var data: List[Byte]
    """In-memory source of input bytes."""
    var position: Int
    """Offset of the next unread byte."""

    def __init__(out self, var data: List[Byte]):
        """Take ownership of a byte list and start reading at offset zero."""
        self.data = data^
        self.position = 0

    def __init__(out self, data: Span[Byte, _]):
        """Copy the span into independent storage and start at offset zero."""
        self.data = List[Byte](capacity=len(data))
        self.data.extend(data)
        self.position = 0

    def __init__(out self, var content: String) raises:
        """Initialize from a string; copies its bytes into an internal buffer.
        """
        self.data = List(content.as_bytes())
        self.position = 0

    comptime requires_init = False
    """Whether the destination must contain initialized bytes before a read."""

    def read_into(mut self, mut dst: Some[ByteSink]) raises:
        """Append available input to the destination. At EOF no bytes are
        added.
        """
        var n = min(dst.remaining(), len(self.data) - self.position)
        dst.extend(self.data[self.position : self.position + n])
        self.position += n

    def exhausted(self) -> Bool:
        """Test whether all source bytes have been consumed."""
        return self.position == len(self.data)

    comptime Position = Int
    """Zero-based index into the memory source."""

    def tell(self) -> Int:
        """Return the next byte offset."""
        return self.position

    def seek(mut self, offset: Int) raises:
        """Move to an absolute byte offset, including EOF."""
        if offset < 0 or offset > len(self.data):
            raise Error("Offset beyond EOF")
        self.position = offset

    def reset(mut self):
        """Reset the read position to the start. Use to re-read the same buffer (e.g. for benchmarking).
        """
        self.position = 0

    def __init__(out self, *, deinit move: Self):
        """Move constructor for Movable trait compliance."""
        self.data = move.data^
        self.position = move.position


def _can_prefetch[R: Reader](source: R) -> Bool:
    # A FileReader may wrap a pipe. Never wait for speculative input from
    # a source that cannot be repositioned or interrupted on early exit.
    comptime if R == FileReader:
        try:
            _ = rebind[FileReader](source).tell()
            return True
        except:
            return False
    else:
        return R == MemoryReader


@doc_hidden
@fieldwise_init
struct ZLib(Movable):
    """Wrapper for zlib library functions."""

    var lib_handle: OwnedDLHandle

    @staticmethod
    def _get_libname() -> StaticString:
        comptime if CompilationTarget.is_macos():
            return "libz.dylib"
        else:
            return "libz.so"

    def __init__(out self) raises:
        """Initialize zlib wrapper."""
        comptime if CompilationTarget.is_linux():
            self.lib_handle = OwnedDLHandle("libz.so.1", flags=2 | 8)
        else:
            self.lib_handle = OwnedDLHandle(Self._get_libname())

    def gzopen(
        self, mut filename: String, mut mode: String
    ) raises -> Optional[c_void_ptr]:
        """Open a gzip file."""
        return self.lib_handle.call[
            "gzopen", Optional[c_void_ptr], c_char_ptr, c_char_ptr
        ](
            filename.as_c_string_span()
            .ptr()
            .unsafe_origin_cast[MutUntrackedOrigin](),
            mode.as_c_string_span()
            .ptr()
            .unsafe_origin_cast[MutUntrackedOrigin](),
        )

    def gzclose(self, file: c_void_ptr) -> c_int:
        """Close a gzip file."""
        return self.lib_handle.call["gzclose", c_int, c_void_ptr](file)

    def gzread(
        self, file: c_void_ptr, buffer: c_void_ptr, length: c_uint
    ) -> c_int:
        """Read from a gzip file."""
        return self.lib_handle.call[
            "gzread", c_int, c_void_ptr, c_void_ptr, c_uint
        ](file, buffer, length)

    def gzwrite(
        self, file: c_void_ptr, buffer: c_void_ptr, length: c_uint
    ) -> c_int:
        """Write to a gzip file."""
        return self.lib_handle.call[
            "gzwrite", c_int, c_void_ptr, c_void_ptr, c_uint
        ](file, buffer, length)


struct GZFile(Movable, Reader):
    """Reader for gzip-compressed files (.gz). Implements the `Reader` trait like `FileReader`.

    Use for .fastq.gz files with `FastqReader`. Some builds auto-detect uncompressed
    files and pass through; see module docstring. Same interface as `FileReader`
    for drop-in use with parsers.

    Example:
        ```mojo
        from blazeseq import GZFile, FastqReader
        var r = GZFile("data.fastq.gz", "rb")
        var parser = FastqReader[GZFile](r^, "illumina_1.8")
        for record in parser.records():
            _ = record.id()
        ```
    """

    var handle: Optional[c_void_ptr]
    """Optional native gzip stream handle."""
    var lib: ZLib
    """Zlib interface used for file operations."""
    var filename: String
    """Path supplied to the gzip library."""
    var mode: String
    """File access and compression mode."""

    def __init__(out self, filename: String, mode: String) raises:
        """Open a gzip file (e.g. mode "rb" for read binary).

        Args:
            filename: Path to the .gz file.
            mode: Open mode (e.g. "rb").

        Raises:
            Error: If the file cannot be opened.
        """
        self.lib = ZLib()
        # Note: must keep filename and mode because gzopen takes a ref to them and they need to live as long as the file is open.
        self.filename = filename
        self.mode = mode
        var handle = self.lib.gzopen(self.filename, self.mode)
        if not handle:
            raise Error("Failed to open gzip file: " + filename)
        self.handle = handle

    def __deinit__(deinit self):
        """Close the file when the object is destroyed."""
        if self.handle:
            _ = self.lib.gzclose(self.handle.value())

    def __init__(out self, *, deinit move: Self):
        """Transfer ownership of the gzip handle without reopening the file."""
        self.handle = move.handle
        self.lib = move.lib^
        self.filename = move.filename^
        self.mode = move.mode^

    comptime requires_init = False
    """Whether the destination must contain initialized bytes before a read."""

    def read_into(mut self, mut dst: Some[ByteSink]) raises:
        """Append available input to the destination. At EOF no bytes are
        added.
        """
        dst.decompress(self)

    def _read_bytes[
        T: AnyType, o: MutOrigin
    ](mut self, dst: Span[T, o]) raises -> Int:
        comptime assert T == Byte or T == MaybeUninit[Byte]
        if not len(dst):
            return 0
        var n = self.lib.lib_handle.call[
            "gzread", Int32, c_void_ptr, Int, UInt32
        ](
            self.handle.value(),
            Int(dst.unsafe_ptr()),
            UInt32(min(len(dst), 2147483647)),
        )
        if n < 0:
            raise Error("Gzip read failed")
        if Int(n) < len(dst):
            # A truncated gzip member can return a positive short read with Z_BUF_ERROR.
            var code: Int32 = 0
            _ = self.lib.lib_handle.call[
                "gzerror", c_char_ptr, c_void_ptr, Int
            ](self.handle.value(), Int(Pointer(to=code)))
            if code != 0:
                raise Error("Incomplete or corrupt gzip input")
        return Int(n)
