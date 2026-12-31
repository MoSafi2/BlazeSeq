"""Bitplane storage for the sequence column of a FASTQ batch."""

from std.memory import pack_bits


struct Encoding:
    """Choose how device batches store sequence bytes.

    Use `dna2` for uppercase ACGT and `dna2n` when N is also possible.
    Neither accepts lowercase bases or ambiguity codes such as R. Use
    `raw` to preserve the original bytes. Packed rows use logical base
    offsets even when adjacent reads share a storage word.
    """

    comptime raw = 0
    """Store one unmodified byte per base."""
    comptime dna2 = 1
    """Pack A, C, G and T into two bits per base."""
    comptime dna2n = 2
    """Pack two-bit bases with an additional mask to preserve N."""


comptime _INVALID_BASE = (
    "Unsupported base for selected DNA encoding. Use dna2n for uppercase "
    "ACGTN or raw to preserve lowercase and other ambiguity codes."
)


comptime _planes[e: Int] = 3 if e == Encoding.dna2n else 2


def _elements[e: Int](bases: Int) -> Int:
    comptime assert e >= 0 and e <= 2, "Invalid DNA encoding"
    comptime if e == Encoding.raw:
        return bases
    else:
        return (bases // 32 + Int(bases % 32 != 0)) * _planes[e]


struct PackedDnaView[e: Int, o: ImmOrigin](Sized, TrivialRegisterPassable):
    """Borrow packed UInt32 words. Row boundaries count logical bases and can fall
    inside a word.
    """

    var words: Span[UInt32, Self.o]
    """Borrowed packed words, including the unknown-base mask for dna2n."""
    var _start: Int
    var _length: Int

    def __init__(
        out self, words: Span[UInt32, Self.o], length: Int, *, start: Int = 0
    ):
        """Select a range within packed words. Both start and length count
        bases, even when the first base falls inside a word.
        """
        comptime assert (
            Self.e == Encoding.dna2 or Self.e == Encoding.dna2n
        ), "Expected packed DNA"
        assert start >= 0 and length >= 0 and length <= Int.max - start
        assert _elements[Self.e](start + length) <= len(words)
        self.words = words
        self._start = start
        self._length = length

    def __len__(self) -> Int:
        """Count logical bases, excluding padding at word boundaries."""
        return self._length

    def is_unknown(self, i: Int) -> Bool:
        """Test the N mask at base i. Always False for dna2."""
        assert i >= 0 and i < self._length
        comptime if Self.e == Encoding.dna2n:
            var pos = self._start + i
            return Bool(
                (self.words[3 * (pos // 32) + 2] >> UInt32(pos % 32)) & 1
            )
        else:
            return False

    def code(self, i: Int) -> Byte:
        """Read a zero-based logical base as A=0, C=1, G=2, T=3 or N=4. Only dna2n
        can return 4.
        """
        if self.is_unknown(i):
            return 4
        var pos = self._start + i
        var k = (pos // 32) * _planes[Self.e]
        var bit = UInt32(pos % 32)
        return Byte(
            ((self.words[k] >> bit) & 1)
            | (((self.words[k + 1] >> bit) & 1) << 1)
        )

    def __getitem__(self, i: Int) -> Byte:
        """Decode a valid zero-based position to an uppercase ASCII byte. Use
        code() for numeric codes.
        """
        var value = self.code(i)
        if value == 4:
            return 78
        return Byte((UInt32(0x54474341) >> (UInt32(value) * 8)) & 255)


def _valid_dna[e: Int](data: Span[Byte, _]) -> Bool:
    comptime V = SIMD[.uint8, 32]
    if len(data) >= 32:
        # Overlap the last vector to cover the tail without reading past it.
        var pos = 0
        while True:
            var x = data.unsafe_ptr().unsafe_load[width=32](pos)
            var ok = x.eq(V(65)) | x.eq(V(67)) | x.eq(V(71)) | x.eq(V(84))
            comptime if e == Encoding.dna2n:
                ok |= x.eq(V(78))
            if UInt32(pack_bits(ok)) != UInt32.max:
                return False
            if pos == len(data) - 32:
                return True
            pos = min(pos + 32, len(data) - 32)
    for c in data:
        if c != 65 and c != 67 and c != 71 and c != 84:
            if e != Encoding.dna2n or c != 78:
                return False
    return True


def _pack[e: Int, o: MutOrigin](src: Span[Byte, _], dst: Span[UInt32, o]):
    """Pack validated rows together. Pad the final group with zero-code A."""
    comptime assert e == Encoding.dna2 or e == Encoding.dna2n
    comptime V = SIMD[.uint8, 32]
    assert len(dst) >= _elements[e](len(src))
    for pos in range(0, len(src), 32):
        var x = V(65)
        if len(src) - pos >= 32:
            x = src.unsafe_ptr().unsafe_load[width=32](pos)
        else:
            for j in range(len(src) - pos):
                x[j] = src[pos + j]
        var k = (pos // 32) * _planes[e]
        var t = x.eq(V(84))
        dst[k] = UInt32(pack_bits(x.eq(V(67)) | t))
        dst[k + 1] = UInt32(pack_bits(x.eq(V(71)) | t))
        comptime if e == Encoding.dna2n:
            dst[k + 2] = UInt32(pack_bits(x.eq(V(78))))
