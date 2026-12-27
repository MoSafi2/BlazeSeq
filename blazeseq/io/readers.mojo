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
comptime Z_STREAM_END = 1
comptime Z_NEED_DICT = 2
comptime Z_ERRNO = -1
comptime Z_STREAM_ERROR = -2
comptime Z_DATA_ERROR = -3
comptime Z_MEM_ERROR = -4
comptime Z_BUF_ERROR = -5
comptime Z_VERSION_ERROR = -6

# Type aliases for C types using modern Pointer API.
# These pointers refer to externally managed C memory; we model that
# explicitly with MutUntrackedOrigin so the types are concrete.
comptime c_void_ptr = Pointer[mut=False, UInt8, MutUntrackedOrigin]
comptime c_char_ptr = Pointer[mut=False, c_char, MutUntrackedOrigin]
comptime c_uint = UInt32
comptime c_int = Int32


from std.memory import MaybeUninit

comptime Destination[needs_init: Bool] = Byte if needs_init else MaybeUninit[
    Byte
]


from blazeseq.io.inflate import Engine


from blazeseq.io.parallel import Parallel


trait ByteSink:
    def parallel(mut self, mut stream: Parallel) raises:
        ...

    def inflate(
        mut self, mut stream: Engine, src: Span[Byte, _]
    ) raises -> Tuple[Int, Bool]:
        ...

    comptime initialized: Bool

    def remaining(self) -> Int:
        ...

    def append(mut self, value: Byte) raises:
        ...

    def extend(mut self, src: Span[Byte, _]) raises:
        ...

    def generate(mut self, n: Int, f: Some[def(Int) -> Byte]) raises:
        ...

    def read_from(mut self, h: FileHandle) raises:
        ...

    def decompress(mut self, mut stream: GZFile) raises:
        ...


trait Tellable:
    """Report the next logical position in the source's own coordinate system.
    """

    comptime Position: Deinitable & Copyable

    def tell(self) raises -> Self.Position:
        ...


trait Seekable(Tellable):
    """Restore a position returned by tell() on the same stream."""

    def seek(mut self, position: Self.Position) raises:
        ...


comptime _can_seek[R: AnyType, P: AnyType] = (
    conforms_to(R, Seekable) and downcast[R, Seekable].Position == P
)
comptime _can_tell[R: AnyType, P: AnyType] = (
    conforms_to(R, Tellable) and downcast[R, Tellable].Position == P
)


trait Reader(Deinitable, Movable):
    def exhausted(self) -> Bool:
        """True only if no further bytes can be delivered without probing."""
        return False

    comptime requires_init: Bool

    def read_into(mut self, mut dst: Some[ByteSink]) raises:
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

    comptime Position = Int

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

    def read_into(mut self, mut dst: Some[ByteSink]) raises:
        dst.read_from(self.handle)


struct MemoryReader(Movable, Reader, Seekable):
    """Reader that reads from an in-memory buffer.

    Use for testing, benchmarking (without disk I/O), or when FASTQ data is
    already in memory. Implements the same Reader trait as FileReader and GZFile.
    """

    var data: List[Byte]
    var position: Int

    def __init__(out self, var data: List[Byte]):
        """Initialize with an owned List[Byte] buffer. Takes ownership of data.
        """
        self.data = data^
        self.position = 0

    def __init__(out self, data: Span[Byte, _]):
        """Initialize with a Span[Byte]; bytes are copied into an internal list.
        """
        self.data = List[Byte](capacity=len(data))
        self.data.extend(data)
        self.position = 0

    def __init__(out self, var content: String) raises:
        """Initialize from a string; copies its bytes into an internal buffer.
        """
        self.data = List(content.as_bytes())
        self.position = 0

    comptime requires_init = False

    def read_into(mut self, mut dst: Some[ByteSink]) raises:
        var n = min(dst.remaining(), len(self.data) - self.position)
        dst.extend(self.data[self.position : self.position + n])
        self.position += n

    def exhausted(self) -> Bool:
        return self.position == len(self.data)

    comptime Position = Int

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
    var lib: ZLib
    var filename: String
    var mode: String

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
        self.handle = move.handle
        self.lib = move.lib^
        self.filename = move.filename^
        self.mode = move.mode^

    comptime requires_init = False

    def read_into(mut self, mut dst: Some[ByteSink]) raises:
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
