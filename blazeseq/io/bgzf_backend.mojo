"""A reusable single-member decoder for checked BGZF frames."""

from std.ffi import OwnedDLHandle
from std.sys.info import CompilationTarget
from std.utils import Variant
from .inflate import Engine


@fieldwise_init
struct BgzfBackend(Equatable, TrivialRegisterPassable):
    """Select the decoder once when opening a BGZF or BAM reader."""

    var _code: Int
    comptime auto = Self(0)
    """Prefer libdeflate and fall back to zlib if loading or symbol lookup fails."""
    comptime libdeflate = Self(1)
    """Require libdeflate with gzip member consumption reporting."""
    comptime zlib = Self(2)
    """Use zlib without probing libdeflate."""

    def __eq__(self, other: Self) -> Bool:
        """Compare backend selections.

        Args:
            other: Requested or resolved backend.

        Returns:
            True for the same selection.
        """
        return self._code == other._code


comptime _LIB = "libdeflate.0.dylib" if CompilationTarget.is_macos() else "libdeflate.so.0"


def _load(name: String) raises -> OwnedDLHandle:
    var lib = OwnedDLHandle(name)
    # Resolve all required symbols before allocating. A library may load but
    # lack the extended gzip API that reports compressed bytes consumed.
    _ = lib.get_function[UInt]("libdeflate_alloc_decompressor")
    _ = lib.get_function[Int32]("libdeflate_gzip_decompress_ex")
    _ = lib.get_function[NoneType]("libdeflate_free_decompressor")
    return lib^


struct _Libdeflate(Movable):
    var lib: OwnedDLHandle
    var context: UInt

    def __init__(out self, var lib: OwnedDLHandle) raises:
        var ctx = lib.call["libdeflate_alloc_decompressor", UInt]()
        if not ctx:
            raise Error("Could not allocate libdeflate decompressor")
        self.lib = lib^
        self.context = ctx

    def __deinit__(deinit self):
        self.lib.call["libdeflate_free_decompressor", NoneType, UInt](
            self.context
        )

    def decode[
        o: MutOrigin
    ](mut self, block: Span[Byte, _], dst: Span[Byte, o], expected: Int) raises:
        var used = UInt(0)
        var made = UInt(0)
        var input_count = Pointer(to=used)
        var output_count = Pointer(to=made)
        var src = block.unsafe_ptr()
        var out_ptr = dst.unsafe_ptr()
        var rc = self.lib.call[
            "libdeflate_gzip_decompress_ex",
            Int32,
            UInt,
            type_of(src),
            UInt,
            type_of(out_ptr),
            UInt,
            type_of(input_count),
            type_of(output_count),
        ](
            self.context,
            src,
            UInt(len(block)),
            out_ptr,
            UInt(len(dst)),
            input_count,
            output_count,
        )
        if rc != 0 or used != UInt(len(block)) or made != UInt(expected):
            raise Error("Invalid BGZF payload or member size")


struct _Decoder(Movable):
    comptime _Choice = Variant[_Libdeflate, Engine]
    var _inner: Self._Choice

    def __init__(out self, backend: BgzfBackend, library: String = _LIB) raises:
        if backend == BgzfBackend.zlib:
            self._inner = Self._Choice(Engine())
            return
        if backend != BgzfBackend.auto and backend != BgzfBackend.libdeflate:
            raise Error("Unknown BGZF backend")
        var lib: OwnedDLHandle
        try:
            lib = _load(library)
        except e:
            if backend == BgzfBackend.libdeflate:
                raise Error("libdeflate unavailable: ", e)
            self._inner = Self._Choice(Engine())
            return
        self._inner = Self._Choice(_Libdeflate(lib^))

    def backend(self) -> BgzfBackend:
        if self._inner.isa[_Libdeflate]():
            return .libdeflate
        return .zlib

    def decode[
        o: MutOrigin
    ](mut self, block: Span[Byte, _], dst: Span[Byte, o], expected: Int) raises:
        # Both gzip wrappers verify CRC32 and ISIZE. Neither may silently
        # accept extra bytes between the gzip trailer and the next BGZF block.
        if self._inner.isa[_Libdeflate]():
            self._inner[_Libdeflate].decode(
                block, dst[: len(dst) - 1], expected
            )
        else:
            self._inner[Engine].reset()
            var (used, made, done) = self._inner[Engine].step(block, dst)
            if not done or used != len(block) or made != expected:
                raise Error("BGZF payload does not match member size")
