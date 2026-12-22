"""Borrowed logical fields over ASCII or packed alignment data."""

from std.builtin.globals import global_constant
from blazeseq.CONSTS import simd_width

comptime SAM = 0
"""Text alignment encoding."""
comptime BAM = 1
"""Packed alignment encoding."""
comptime OWNED = 2
"""Encoding selected by an owned record at runtime."""
comptime _CHECKED_BAM = 3
"""Internal BAM row with a validated logical layout ready for decoding."""


def _letter(c: Byte) -> Bool:
    return (65 <= c and c <= 90) or (97 <= c and c <= 122)


def _valid_sequence(data: Span[Byte, _]) -> Bool:
    """Check SAM sequence content after handling the missing-field marker."""
    var i = 0
    while i + simd_width <= len(data):
        var v = data.unsafe_ptr().unsafe_load[width=simd_width](i)
        var lower = v | 32
        if ((lower.lt(97) | lower.gt(122)) & v.ne(61) & v.ne(46)).reduce_or():
            return False
        i += simd_width
    for ch in data[i:]:
        if not _letter(ch) and ch != 61 and ch != 46:
            return False
    return True


def _valid_tag_name(first: Byte, second: Byte) -> Bool:
    return _letter(first) and (_letter(second) or 48 <= second <= 57)


@inline(.always)
def _le32(data: Span[Byte, _], p: Int) -> Int:
    return Int(
        UInt32.from_bytes[endian=.little](
            [data[p], data[p + 1], data[p + 2], data[p + 3]]
        )
    )


trait AlignmentBytes(Deinitable, ImplicitlyCopyable, Sized, Writable):
    """Read an ASCII base or a numeric Phred score by index."""

    def __getitem__(self, i: Int) raises -> Byte:
        """Read one byte by zero-based index, raising for missing positions."""
        ...

    def _byte_at(self, i: Int) -> Byte:
        """Read a decoded value at a known valid index."""
        ...

    def __iter__(self) -> _ByteIter[Self]:
        """Iterate over ASCII bases or numeric Phred scores in stored order."""
        return _ByteIter[Self](self, 0)

    def decode_into(self, mut dst: List[Byte]):
        """Replace dst with decoded values, clearing it for a missing field."""
        dst.clear()
        dst.reserve(len(self))
        for value in self:
            dst.append(value)


trait AlignmentBases(AlignmentBytes):
    """Validated sequence bases in stored order, including packed BAM."""

    pass


@fieldwise_init
struct _ByteIter[Field: AlignmentBytes](Iterator):
    comptime Element = Byte
    var field: Self.Field
    var index: Int

    def __next__(mut self) raises StopIteration -> Byte:
        if self.index >= len(self.field):
            raise StopIteration()
        self.index += 1
        return self.field._byte_at(self.index - 1)


comptime _ALPHABET = "=ACMGRSVTWYHKDBN"


def _base_pairs() -> Array[SIMD[DType.uint8, 2], 256]:
    # One packed byte selects two ASCII bases in storage order.
    var alphabet = StringSpan(_ALPHABET).as_bytes()
    var pairs = Array[SIMD[DType.uint8, 2], 256](fill=0)
    for i in range(256):
        pairs[i] = SIMD[DType.uint8, 2](alphabet[i >> 4], alphabet[i & 15])
    return pairs^


comptime _PAIRS = _base_pairs()


@fieldwise_init
struct AlignmentSequence[o: ImmOrigin, encoding: Int](
    AlignmentBases, ImplicitlyCopyable
):
    """Bases in stored orientation. Indexing yields an ASCII byte."""

    var _bytes: Span[Byte, Self.o]
    var _size: Int
    var _packed: Bool

    def __len__(self) -> Int:
        """Return the number of available values."""
        return self._size

    def __getitem__(self, i: Int) raises -> Byte:
        """Read one byte by zero-based index, raising for missing positions."""
        if i < 0 or i >= self._size:
            raise Error("Invalid base index")
        return self._byte_at(i)

    @inline(.always)
    def _is_packed(self) -> Bool:
        comptime if Self.encoding == OWNED:
            return self._packed
        else:
            return Self.encoding == BAM or Self.encoding == _CHECKED_BAM

    def _byte_at(self, i: Int) -> Byte:
        if self._is_packed():
            var x = Int(self._bytes[i // 2])
            return StringSpan(_ALPHABET).as_bytes()[
                (x >> ((1 - i % 2) * 4)) & 15
            ]
        return self._bytes[i]

    def decode_into(self, mut dst: List[Byte]):
        """Replace dst with ASCII bases, ignoring the odd BAM padding nibble."""
        if not self._is_packed():
            dst.clear()
            dst.extend(self._bytes)
            return
        dst.resize(self._size, 0)
        ref pairs = global_constant[_PAIRS]()
        for i in range(self._size // 2):
            # Two output lanes fit because only complete pairs enter the loop.
            dst.unsafe_ptr().unsafe_store(2 * i, pairs[Int(self._bytes[i])])
        if self._size & 1:
            dst[self._size - 1] = self._byte_at(self._size - 1)

    def write_to[w: Writer](self, mut writer: w):
        """Write bases as ASCII text."""
        for i in range(self._size):
            writer.write(chr(Int(self._byte_at(i))))


@fieldwise_init
struct AlignmentQuality[o: ImmOrigin](AlignmentBytes, ImplicitlyCopyable):
    """Numeric Phred scores. String formatting uses Phred+33."""

    var _bytes: Span[Byte, Self.o]
    var _offset: Byte

    def __len__(self) -> Int:
        """Return the number of available values."""
        return len(self._bytes)

    def __getitem__(self, i: Int) raises -> Byte:
        """Read one byte by zero-based index, raising for missing positions."""
        if i < 0 or i >= len(self):
            raise Error("Missing quality or invalid quality index")
        return self._byte_at(i)

    def _byte_at(self, i: Int) -> Byte:
        return self._bytes[i] - self._offset

    def decode_into(self, mut dst: List[Byte]):
        """Copy numeric scores or remove the SAM offset in full vectors."""
        if self._offset == 0:
            dst.clear()
            dst.extend(self._bytes)
            return
        dst.resize(len(self), 0)
        var i = 0
        while i + simd_width <= len(self):
            var v = self._bytes.unsafe_ptr().unsafe_load[width=simd_width](i)
            dst.unsafe_ptr().unsafe_store(i, v - self._offset)
            i += simd_width
        while i < len(self):
            dst[i] = self._byte_at(i)
            i += 1

    def write_to[w: Writer](self, mut writer: w):
        """Write quality scores as Phred+33 text."""
        for b in self._bytes:
            writer.write(chr(Int(b) - Int(self._offset) + 33))


@fieldwise_init
struct CigarKind(Equatable, ImplicitlyCopyable, Writable):
    """Operation type shared by SAM text and packed BAM CIGARs."""

    var code: Byte
    """ASCII operation symbol."""

    comptime MATCH = Self(77)
    """Alignment match or mismatch (M)."""
    comptime INSERTION = Self(73)
    """Insertion relative to the reference (I)."""
    comptime DELETION = Self(68)
    """Deletion relative to the reference (D)."""
    comptime SKIP = Self(78)
    """Skipped reference region (N)."""
    comptime SOFT_CLIP = Self(83)
    """Clipped bases retained in the query (S)."""
    comptime HARD_CLIP = Self(72)
    """Clipped bases absent from the query (H)."""
    comptime PAD = Self(80)
    """Padding (P)."""
    comptime EQUAL = Self(61)
    """Exact sequence match (=)."""
    comptime MISMATCH = Self(88)
    """Sequence mismatch (X)."""

    @staticmethod
    def _bam(code: Int) -> Self:
        return Self(StringSpan("MIDNSHP=X").as_bytes()[code])

    def __eq__(self, other: Self) -> Bool:
        """Compare operation symbols.

        Args:
            other: Operation kind to compare.

        Returns:
            True when both symbols are identical.
        """
        return self.code == other.code

    def consumes_query(self) -> Bool:
        """Return whether this operation advances the query cursor.

        Returns:
            True for M, I, S, = and X.
        """
        return (
            self == Self.MATCH
            or self == Self.INSERTION
            or self == Self.SOFT_CLIP
            or self == Self.EQUAL
            or self == Self.MISMATCH
        )

    def consumes_reference(self) -> Bool:
        """Return whether this operation advances the reference cursor.

        Returns:
            True for M, D, N, = and X.
        """
        return (
            self == Self.MATCH
            or self == Self.DELETION
            or self == Self.SKIP
            or self == Self.EQUAL
            or self == Self.MISMATCH
        )

    def write_to[w: Writer](self, mut writer: w):
        """Write the one-character operation symbol.

        Parameters:
            w: Destination writer type.

        Args:
            writer: Destination for the formatted text.
        """
        writer.write(chr(Int(self.code)))


@fieldwise_init
struct CigarOp(ImplicitlyCopyable, Writable):
    """A decoded operation that can outlive its alignment."""

    var length: Int
    """Run length from the CIGAR."""
    var kind: CigarKind
    """Operation type."""

    def write_to[w: Writer](self, mut writer: w):
        """Write a decimal length followed by the operation symbol.

        Parameters:
            w: Destination writer type.

        Args:
            writer: Destination for the formatted text.
        """
        writer.write(self.length, self.kind)


@fieldwise_init
struct _CigarStats(ImplicitlyCopyable):
    var count: Int
    var query: Int
    var span: Int

    def add(mut self, kind: CigarKind, length: Int):
        self.count += 1
        if kind.consumes_query():
            self.query += length
        if kind.consumes_reference():
            self.span += length


trait CigarIterator(Deinitable, Movable):
    """An iterator yielding typed CIGAR operations."""

    def __next__(mut self) raises StopIteration -> CigarOp:
        """Read the next operation.

        Returns:
            An independent length and operation kind.

        Raises:
            StopIteration after the last operation.
        """
        ...


trait CigarOperations(Deinitable, Sized, Writable):
    """Logical CIGAR operations available to generic alignment consumers."""

    comptime Iter: CigarIterator
    """Forward iterator borrowing the alignment."""

    def __iter__(self) -> Self.Iter:
        """Visit logical operations in stored order.

        Returns:
            A forward iterator borrowing the alignment.
        """
        ...

    def decode_into(self, mut dst: List[CigarOp]):
        """Replace dst with logical operations, clearing it for a missing CIGAR.
        """
        dst.clear()
        dst.reserve(len(self))
        for op in self:
            dst.append(op)

    def query_length(self) -> Int:
        """Count query bases consumed, including soft clips.

        Returns:
            The sum of M, I, S, = and X lengths.
        """
        ...

    def reference_span(self) -> Int:
        """Count reference bases consumed, including deletions and skips.

        Returns:
            The sum of M, D, N, = and X lengths.
        """
        ...


@fieldwise_init
struct AlignmentCigar[o: ImmOrigin](CigarOperations, ImplicitlyCopyable):
    """Borrow a logical CIGAR. Missing CIGARs are empty.

    Parameters:
        o: Lifetime of the backing alignment.
    """

    comptime Iter = _CigarIter[Self.o]
    """Typed iterator over the native representation."""

    var _bytes: Span[Byte, Self.o]
    var _packed: Bool
    var _stats: _CigarStats

    def __len__(self) -> Int:
        """Return the number of logical operations.

        Returns:
            The operation count after resolving long CIGARs.
        """
        return self._stats.count

    def query_length(self) -> Int:
        """Count M, I, S, = and X bases, independent of stored sequence.

        Returns:
            Query length from the CIGAR, or zero when absent.
        """
        return self._stats.query

    def reference_span(self) -> Int:
        """Count M, D, N, = and X bases, with no minimum span.

        Returns:
            The reference span, or zero when absent.
        """
        return self._stats.span

    def __iter__(self) -> Self.Iter:
        """Decode operations lazily from the validated record bytes.

        Returns:
            A fresh iterator borrowing the CIGAR bytes.
        """
        return Self.Iter(self._bytes, self._packed, 0)

    def write_to[w: Writer](self, mut writer: w):
        """Write the decoded CIGAR or an empty string.

        Parameters:
            w: Destination writer type.

        Args:
            writer: Destination for the formatted text.
        """
        if self._packed:
            for op in self:
                writer.write(op)
        else:
            writer.write(StringSpan(unsafe_from_utf8=self._bytes))


@fieldwise_init
struct _CigarIter[o: ImmOrigin](CigarIterator, Iterator):
    comptime Element = CigarOp
    var data: Span[Byte, Self.o]
    var packed: Bool
    var offset: Int

    def __next__(mut self) raises StopIteration -> CigarOp:
        var i = self.offset
        if i >= len(self.data):
            raise StopIteration()
        if self.packed:
            var word = _le32(self.data, i)
            self.offset += 4
            return CigarOp(word >> 4, CigarKind._bam(word & 15))
        # The checked SAM scanner guarantees a symbol after every run.
        var length = 0
        while 48 <= self.data[i] <= 57:
            length = length * 10 + Int(self.data[i]) - 48
            i += 1
        self.offset = i + 1
        return CigarOp(length, CigarKind(self.data[i]))
