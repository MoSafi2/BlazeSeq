"""Borrowed logical fields over ASCII or packed alignment data."""

comptime SAM = 0
"""Text alignment encoding."""
comptime BAM = 1
"""Packed alignment encoding."""
comptime OWNED = 2
"""Encoding selected by an owned record at runtime."""


def _letter(c: Byte) -> Bool:
    return (65 <= c and c <= 90) or (97 <= c and c <= 122)


def _valid_tag_name(first: Byte, second: Byte) -> Bool:
    return _letter(first) and (_letter(second) or 48 <= second <= 57)


def _le32(data: Span[Byte, _], p: Int) -> Int:
    return (
        Int(data[p])
        | (Int(data[p + 1]) << 8)
        | (Int(data[p + 2]) << 16)
        | (Int(data[p + 3]) << 24)
    )


trait AlignmentBytes(Deinitable, Sized, Writable):
    """Read an ASCII base or a numeric Phred score by index."""

    def __getitem__(self, i: Int) raises -> Byte:
        """Read one byte by zero-based index, raising for missing positions."""
        ...


@fieldwise_init
struct AlignmentSequence[o: ImmOrigin, encoding: Int](
    AlignmentBytes, ImplicitlyCopyable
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
        return self._base(i)

    def _base(self, i: Int) -> Byte:
        var packed = (
            self._packed if Self.encoding == OWNED else Self.encoding == BAM
        )
        if packed:
            var x = Int(self._bytes[i // 2])
            var alphabet = StringSpan("=ACMGRSVTWYHKDBN")
            return alphabet.as_bytes()[(x >> ((1 - i % 2) * 4)) & 15]
        return self._bytes[i]

    def write_to[w: Writer](self, mut writer: w):
        """Write bases as ASCII text."""
        for i in range(self._size):
            writer.write(chr(Int(self._base(i))))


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
        return self._bytes[i] - self._offset

    def write_to[w: Writer](self, mut writer: w):
        """Write quality scores as Phred+33 text."""
        for b in self._bytes:
            writer.write(chr(Int(b) - Int(self._offset) + 33))


@fieldwise_init
struct AlignmentCigar[o: ImmOrigin](ImplicitlyCopyable, Writable):
    """Format CIGAR on demand. An unavailable CIGAR prints as empty."""

    var _bytes: Span[Byte, Self.o]
    var _packed: Bool

    def write_to[w: Writer](self, mut writer: w):
        """Write the decoded CIGAR or an empty string."""
        if self._packed:
            var codes = StringSpan("MIDNSHP=X")
            for p in range(0, len(self._bytes), 4):
                var op = _le32(self._bytes, p)
                writer.write(op >> 4, chr(Int(codes.as_bytes()[op & 15])))
        else:
            writer.write(StringSpan(unsafe_from_utf8=self._bytes))
