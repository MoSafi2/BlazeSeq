from std.memory import MaybeUninit, unsafe_memcpy
from std.memory.alloc import alloc, Layout, ManagedAllocation
from std.ffi import OwnedDLHandle
from std.sys import size_of

from std.sys.info import CompilationTarget


# z_stream on the supported LP64 targets. zlib stores a back-pointer,
# so moving the reader must never move the stream itself.
struct Z(Movable):
    var src: UInt
    var left: UInt32
    var tin: UInt
    var dst: UInt
    var space: UInt32
    var tout: UInt
    var msg: UInt
    var state: UInt
    var alloc_fn: UInt
    var free_fn: UInt
    var opaque: UInt
    var kind: Int32
    var adler: UInt
    var reserved: UInt

    def __init__(out self):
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
    var lib: OwnedDLHandle
    var z: ManagedAllocation[Z]

    def __init__(out self) raises:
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
        var p = self.z.unsafe_ptr()
        _ = self.lib.call["inflateEnd", Int32, type_of(p)](p)

    def reset(mut self) raises:
        var p = self.z.unsafe_ptr()
        if self.lib.call["inflateReset", Int32, type_of(p)](p) != 0:
            raise Error("reset")

    @inline(.always)
    def step[
        T: AnyType, o: MutOrigin
    ](mut self, src: Span[Byte, _], dst: Span[T, o]) raises -> Tuple[
        Int, Int, Bool
    ]:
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
