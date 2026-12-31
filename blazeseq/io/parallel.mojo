"""Private LP64 bridge to rapidgzip-mojo 0.2.x."""

from std.ffi import OwnedDLHandle, external_call
from std.io.file_descriptor import RawFileDescriptor
from std.memory import MaybeUninit
from std.sys import stderr
from std.sys.info import CompilationTarget, num_logical_cores


def budget(threads: Int) raises -> Int:
    """Resolve zero to the available logical core count. Positive values request
    that many workers. Values outside 0 through 4294967295 raise.
    """
    if threads < 0 or threads > 4294967295:
        raise Error("Invalid thread count")
    return max(1, num_logical_cores()) if threads == 0 else threads


def _native_fd(handle: FileHandle) -> Int32:
    # Darwin declares dup with a scalar C int. Passing the Mojo wrapper
    # directly gives LLVM a conflicting single-field struct signature.
    return RawFileDescriptor(handle)._raw()


def seekable(handle: FileHandle) raises -> Bool:
    """Test whether the file handle supports repositioning."""
    # Mojo 1.3's FileHandle.seek lowers the descriptor to i64 on Darwin
    # and i32 on Linux. Both calls must emit the same LLVM declaration.
    var fd = _native_fd(handle)
    var offset: Int
    comptime if CompilationTarget.is_macos():
        offset = external_call["lseek", Int](Int(fd), Int(0), Int(1))
    else:
        offset = external_call["lseek", Int](fd, Int(0), Int(1))
    if offset >= 0:
        return True
    var code: Int32
    comptime if CompilationTarget.is_linux():
        code = external_call[
            "__errno_location", Pointer[Int32, MutUntrackedOrigin]
        ]()[]
    else:
        code = external_call["__error", Pointer[Int32, MutUntrackedOrigin]]()[]
    if code == 29:
        return False  # ESPIPE
    raise Error("Failed to check input position, errno ", code)


struct Parallel(Movable):
    """Parallel gzip decoder bound to an input file."""
    var lib: OwnedDLHandle
    """Library handle keeping the parallel backend loaded."""
    var handle: Int
    """Native decoder handle."""
    var workers: Int
    """Configured number of decompression workers."""

    def __init__(
        out self, var lib: OwnedDLHandle, file: FileHandle, workers: Int
    ) raises:
        """Create a file decoder using the supplied library and worker count. Use
        `open_parallel()` to handle an unavailable backend.
        """
        self.lib = lib^
        self.workers = workers
        self.handle = 0
        # The path ABI opens a native reader on the already selected file.
        # Keep a duplicate alive through rg_open, then retire the probe reader.
        var fd = external_call["dup", Int32](_native_fd(file))
        if fd < 0:
            raise Error("Cannot duplicate compressed input")
        var path = String("/dev/fd/") + String(fd)
        var name = path.as_c_string_span().ptr()
        var out_ptr = Pointer(to=self.handle)
        var rc = self.lib.call[
            "rg_open",
            Int32,
            type_of(out_ptr),
            type_of(name),
            Int,
            UInt,
            UInt32,
            UInt,
            Int32,
            Int32,
            Int32,
        ](out_ptr, name, 0, 0, UInt32(workers), 4194304, 1, 0, 1)
        _ = external_call["close", Int32](fd)
        if rc != 0:
            raise self.error()

    def error(self) -> Error:
        """Retrieve the backend’s diagnostic as a Mojo error."""
        var msg = self.lib.call["rg_error", Pointer[Byte, ImmUntrackedOrigin]]()
        return Error(String(unsafe_from_utf8_ptr=msg))

    def __deinit__(deinit self):
        """Release native decompression resources when the reader is dropped."""
        if self.handle:
            self.lib.call["rg_close", NoneType, Int](self.handle)

    def read[T: AnyType, o: MutOrigin](mut self, dst: Span[T, o]) raises -> Int:
        """Fill the destination with decompressed data and return the number
        of bytes produced.
        """
        comptime assert T == Byte or T == MaybeUninit[Byte]
        var n = UInt(0)
        var ptr = Pointer(to=n)
        var rc = self.lib.call["rg_read", Int32, Int, Int, UInt, type_of(ptr)](
            self.handle, Int(dst.unsafe_ptr()), UInt(len(dst)), ptr
        )
        if rc != 0 or n > UInt(len(dst)):
            raise self.error()
        return Int(n)


def open_parallel(file: FileHandle, workers: Int) raises -> Optional[Parallel]:
    """Try to open the parallel decoder. A missing backend can leave the
    caller on the serial path.
    """
    var lib: OwnedDLHandle
    try:
        comptime if CompilationTarget.is_macos():
            lib = OwnedDLHandle("librapidgzip_shim.dylib")
        else:
            lib = OwnedDLHandle("librapidgzip_shim.so")
    except e:
        print(
            "Parallel gzip unavailable, using serial decompression",
            e,
            file=stderr,
        )
        return None
    return Parallel(lib^, file, workers)
