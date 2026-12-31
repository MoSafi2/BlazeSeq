from std.memory import MaybeUninit, unsafe_memcpy
from std.memory.alloc import alloc, Layout, ManagedAllocation
from std.ffi import OwnedDLHandle
from std.sys import size_of

from std.sys.info import CompilationTarget


# z_stream on the supported LP64 targets. zlib stores a back-pointer,
# so moving the reader must never move the stream itself.
struct Z(Movable):
    """Layout of the zlib stream state shared with the native inflater."""
    var src: UInt
    """Address of the next compressed input byte."""
    var left: UInt32
    """Number of available input bytes."""
    var tin: UInt
    """Total bytes consumed by zlib."""
    var dst: UInt
    """Address of the next output byte."""
    var space: UInt32
    """Remaining writable output bytes."""
    var tout: UInt
    """Total decompressed bytes produced."""
    var msg: UInt
    """Diagnostic string provided by zlib on failure."""
    var state: UInt
    """Opaque native inflater state."""
    var alloc_fn: UInt
    """Allocation callback for zlib."""
    var free_fn: UInt
    """Deallocation callback for zlib."""
    var opaque: UInt
    """User data passed to memory callbacks."""
    var kind: Int32
    """Data type indication from zlib."""
    var adler: UInt
    """Running checksum maintained by zlib."""
    var reserved: UInt
    """Reserved ABI field for zlib."""

    def __init__(out self):
        """Initialize stream fields before passing the structure to zlib."""
        self.src = 0
        self.left = 0
        self.tin = 0
        self.dst = 0
        self.space = 0
        self.tout = 0
        self.msg = 0
        self.state = 0
        self.alloc_fn = 0
        self.free_fn = 0
        self.opaque = 0
        self.kind = 0
        self.adler = 0
        self.reserved = 0


struct Engine(Movable):
    """Stateful gzip inflater for incremental reads into caller-provided
    storage.
    """
    var lib: OwnedDLHandle
    """Library handle keeping zlib entry points available."""
    var z: ManagedAllocation[Z]
    """Native stream state retained between chunks."""

    def __init__(out self) raises:
        """Load zlib and initialize state for a gzip stream. Reuse the engine with
        `reset()` between members.
        """
        comptime assert size_of[Z]() == 112
        comptime if CompilationTarget.is_linux():
            # RTLD_NOW | RTLD_DEEPBIND. LLVM also exports inflateReset.
            self.lib = OwnedDLHandle("libz.so.1", flags=2 | 8)
        else:
            self.lib = OwnedDLHandle("libz.dylib")
        self.z = alloc(Layout[Z](length=1)).into_managed()
        var p = self.z.unsafe_ptr()
        p.unsafe_write(Z())
        var ver = self.lib.call["zlibVersion", UInt]()
        var rc = self.lib.call[
            "inflateInit2_", Int32, type_of(p), Int32, UInt, Int32
        ](p, Int32(31), ver, Int32(size_of[Z]()))
        if rc != 0:
            raise Error("zlib initialization failed ", rc)

    def __deinit__(deinit self):
        """Release native decompression resources when the reader is dropped."""
        var p = self.z.unsafe_ptr()
        _ = self.lib.call["inflateEnd", Int32, type_of(p)](p)

    def reset(mut self) raises:
        """Reset inflate state for the next compressed member. The caller still
        supplies the remaining input bytes.
        """
        var p = self.z.unsafe_ptr()
        if self.lib.call["inflateReset", Int32, type_of(p)](p) != 0:
            raise Error("reset")

    @inline(.always)
    def step[
        T: AnyType, o: MutOrigin
    ](mut self, src: Span[Byte, _], dst: Span[T, o]) raises -> Tuple[
        Int, Int, Bool
    ]:
        """Inflate into the destination and report input consumed, output
        produced and whether the member ended.
        """
        comptime assert T == Byte or T == MaybeUninit[Byte]
        var p = self.z.unsafe_ptr()
        var n = min(len(dst), 4294967295)
        var m = min(len(src), 4294967295)
        p[].src = UInt(Int(src.unsafe_ptr()))
        p[].left = UInt32(m)
        p[].dst = UInt(Int(dst.unsafe_ptr()))
        p[].space = UInt32(n)
        var rc = self.lib.call["inflate", Int32, type_of(p), Int32](p, Int32(0))
        p[].src = 0
        p[].dst = 0
        var used = m - Int(p[].left)
        var made = n - Int(p[].space)
        if rc != 0 and rc != 1 and rc != -5:
            raise Error("Invalid gzip stream ", rc)
        if used < 0 or made < 0:
            raise Error("counts")
        return (used, made, rc == 1)
