"""Allocation-free BAM access for kernels over the native batch layout.

The caller supplies spans of the active bytes and offsets. These borrowed
views never allocate, throw or depend on a host dictionary.
"""

from blazeseq.alignment.record import AlignmentFlags
from blazeseq.alignment.fields import CigarKind, CigarOp


@inline(.always)
def _word(d: Span[Byte, _], p: Int) -> Int:
    return (
        Int(d[p])
        | (Int(d[p + 1]) << 8)
        | (Int(d[p + 2]) << 16)
        | (Int(d[p + 3]) << 24)
    )


@fieldwise_init
struct DeviceBamSequence[o: ImmOrigin](ImplicitlyCopyable, Sized):
    """Stored orientation. The final padding nibble is outside len(self)."""

    var packed: Span[Byte, Self.o]
    """BAM sequence bytes with the first base in the high nibble."""
    var _length: Int

    def __len__(self) -> Int:
        """Count bases, excluding a possible padding nibble."""
        return self._length

    def code(self, i: Int) -> Byte:
        """Read a four-bit BAM code at a valid zero-based query offset. For
        example, A is 1 and N is 15.
        """
        assert 0 <= i < self._length
        return (self.packed[i // 2] >> Byte(4 - 4 * (i & 1))) & 15

    def __getitem__(self, i: Int) -> Byte:
        """Return an ASCII base at a valid index, including ambiguities."""
        var c = self.code(i)
        # Little-endian byte tables for =ACMGRSV and TWYHKDBN.
        var table = UInt64(0x565352474D43413D) if c < 8 else UInt64(
            0x4E42444B48595754
        )
        return Byte(table >> UInt64((c & 7) * 8))


@fieldwise_init
struct DeviceBamCigar[o: ImmOrigin](ImplicitlyCopyable, Sized):
    """Checked logical operations including the long-CIGAR representation."""

    var _data: Span[Byte, Self.o]

    def __len__(self) -> Int:
        """Count four-byte CIGAR operations."""
        return len(self._data) // 4

    def word(self, i: Int) -> Int:
        """Return the packed operation at a valid index."""
        assert 0 <= i < len(self)
        return _word(self._data, i * 4)

    def __getitem__(self, i: Int) -> CigarOp:
        """Decode one packed CIGAR word at a valid zero-based operation
        index.
        """
        var w = self.word(i)
        var code = w & 15
        # MIDNSHP= followed by X.
        var symbol = Byte(88) if code == 8 else Byte(
            UInt64(0x3D5048534E44494D) >> UInt64(8 * (code & 7))
        )
        return CigarOp(w >> 4, CigarKind(symbol))


@fieldwise_init
struct DeviceBamTag[o: ImmOrigin](ImplicitlyCopyable):
    """Native tag type and payload. Arrays omit their subtype and count.
    Text excludes its terminator. A zero kind represents an absent key.
    """

    var kind: Byte
    """BAM type byte, or zero when no tag was found."""
    var subtype: Byte
    """Element type byte for an array tag."""
    var payload: Span[Byte, Self.o]
    """Borrowed tag value bytes in BAM encoding."""

    def found(self) -> Bool:
        """Test whether lookup returned a tag before accessing its payload."""
        return self.kind != 0

    def as_int(self) -> Optional[Int]:
        """Sign- or zero-extend a scalar integer. Other types return None."""
        var k = self.kind
        if k == 99 or k == 67:
            return Int(Int8(self.payload[0])) if k == 99 else Int(
                self.payload[0]
            )
        if k == 115 or k == 83:
            var x = Int(self.payload[0]) | (Int(self.payload[1]) << 8)
            return Int(Int16(x)) if k == 115 else x
        if k == 105 or k == 73:
            var x = _word(self.payload, 0)
            return Int(Int32(x)) if k == 105 else x
        return None


def _letter(c: Byte) -> Int:
    if 65 <= c <= 90:
        return Int(c) - 65
    if 97 <= c <= 122:
        return Int(c) - 97 + 26
    if 48 <= c <= 57:
        return Int(c) - 48 + 52
    return 62


def _width(c: Byte) -> Int:
    if c == 99 or c == 67 or c == 65:
        return 1
    if c == 115 or c == 83:
        return 2
    if c == 105 or c == 73 or c == 102:
        return 4
    return 8 if c == 100 else 0


@fieldwise_init
struct DeviceBamView[o: ImmOrigin](ImplicitlyCopyable):
    """Borrow one bounded device record. IDs and zero-based starts use -1 for
    missing values. Use `valid_coordinates()` with the source dictionary size
    before indexing reference data.
    """

    var _body: Span[Byte, Self.o]
    var _seq: Int
    var _qual: Int
    var _aux: Int

    def flags(self) -> AlignmentFlags:
        """Read the SAM flag bits from the BAM core."""
        return AlignmentFlags(
            UInt16(self._body[14]) | (UInt16(self._body[15]) << 8)
        )

    def mapping_quality(self) -> Optional[Byte]:
        """Return MAPQ or None for the unavailable value 255."""
        if self._body[9] == 255:
            return None
        return self._body[9]

    def reference_id(self) -> Int:
        """Return the zero-based header index of the reference, or -1 if
        missing.
        """
        return Int(Int32(_word(self._body, 0)))

    def start(self) -> Int:
        """Return the zero-based alignment start, or -1 if missing."""
        return Int(Int32(_word(self._body, 4)))

    def mate_reference_id(self) -> Int:
        """Return the zero-based header index of the mate reference, or -1 if
        missing.
        """
        return Int(Int32(_word(self._body, 20)))

    def mate_start(self) -> Int:
        """Return the mate’s zero-based alignment start, or -1 if missing."""
        return Int(Int32(_word(self._body, 24)))

    def template_length(self) -> Int:
        """Return the signed template length in bases."""
        return Int(Int32(_word(self._body, 28)))

    def valid_coordinates(self, references: Int) -> Bool:
        """Check both reference IDs against the dictionary size and reject
        positions below the missing sentinel. This does not check contig
        lengths.
        """
        return (
            -1 <= self.reference_id() < references
            and -1 <= self.mate_reference_id() < references
            and self.start() >= -1
            and self.mate_start() >= -1
        )

    def qname(self) -> Optional[Span[Byte, Self.o]]:
        """Empty for '*', None for an invalid or unterminated name."""
        var end = 31 + Int(self._body[8])
        if end < 33 or self._body[end] != 0:
            return None
        for i in range(32, end):
            var c = self._body[i]
            if c < 33 or c > 126 or c == 64:
                return None
        if end == 33 and self._body[32] == 42:
            end = 32
        return self._body[32:end]

    def sequence(self) -> DeviceBamSequence[Self.o]:
        """Borrow packed bases without expanding them into ASCII."""
        return DeviceBamSequence(
            self._body[self._seq : self._qual], self._aux - self._qual
        )

    def quality(self) -> Optional[Span[Byte, Self.o]]:
        """Return numeric scores, empty for missing, None for invalid QUAL."""
        var scores = self._body[self._qual : self._aux]
        if len(scores) and scores[0] == 255:
            for i in range(len(scores)):
                if scores[i] != 255:
                    return None
            return scores[:0]
        for i in range(len(scores)):
            if scores[i] > 93:
                return None
        return scores

    def _placeholder(self) -> Bool:
        var start = 32 + Int(self._body[8])
        return (
            self._seq == start + 8
            and _word(self._body, start) == (self._aux - self._qual) * 16 + 4
            and (self._body[start + 4] & 15) == 3
        )

    def raw_tags(self) -> Span[Byte, Self.o]:
        """Borrow unvalidated auxiliary bytes."""
        return self._body[self._aux :]

    def tag(self, first: Byte, second: Byte) -> Optional[DeviceBamTag[Self.o]]:
        """Scan for two ASCII key bytes. None signals invalid tags or key."""
        if _letter(first) >= 52 or _letter(second) >= 62:
            return None
        var d = self.raw_tags()
        var result = DeviceBamTag(Byte(0), Byte(0), d[:0])
        var seen = Array[UInt64, 52](fill=0)
        var placeholder = self._placeholder()
        var i = 0
        while i < len(d):
            if len(d) - i < 3:
                return None
            var a = d[i]
            var b = d[i + 1]
            var k = d[i + 2]
            var x = _letter(a)
            var y = _letter(b)
            if x >= 52 or y >= 62:
                return None
            var bit = UInt64(1) << UInt64(y)
            if seen[x] & bit:
                return None
            seen[x] |= bit
            i += 3
            var sub = Byte(0)
            var begin = i
            var end: Int
            if k == 66:
                if len(d) - i < 5:
                    return None
                sub = d[i]
                var width = _width(sub)
                if width == 0 or sub == 65 or sub == 100:
                    return None
                begin += 5
                end = begin + width * _word(d, i + 1)
                i = end
            elif k == 90 or k == 72:
                while i < len(d) and d[i] != 0:
                    if k == 72 and not (48 <= d[i] <= 57 or 65 <= d[i] <= 70):
                        return None
                    i += 1
                if i == len(d) or (k == 72 and (i - begin) % 2 != 0):
                    return None
                end = i
                i += 1
            else:
                var width = _width(k)
                if not width or width > len(d) - i:
                    return None
                if k == 65 and not 33 <= d[i] <= 126:
                    return None
                i += width
                end = i
            if end > len(d):
                return None
            if (
                placeholder
                and a == 67
                and b == 71
                and (sub != 73 or end == begin)
            ):
                return None
            if a == first and b == second:
                result = DeviceBamTag(k, sub, d[begin:end])
        return result

    def cigar(self) -> Optional[DeviceBamCigar[Self.o]]:
        """None on malformed operations, placeholder or query length mismatch.
        """
        var ops = self._body[32 + Int(self._body[8]) : self._seq]
        if self._aux < len(self._body) and self._placeholder():
            guard case .some(cg) = self.tag(67, 71) else:
                return None
            if cg.found():
                ops = cg.payload
        var query = 0
        for i in range(0, len(ops), 4):
            var w = _word(ops, i)
            var code = w & 15
            if code > 8:
                return None
            if code == 0 or code == 1 or code == 4 or code >= 7:
                query += w >> 4
        if (
            self._aux != self._qual
            and len(ops)
            and query != self._aux - self._qual
        ):
            return None
        return DeviceBamCigar(ops)


@fieldwise_init
struct DeviceBamBatchView[d: ImmOrigin, o: ImmOrigin](
    ImplicitlyCopyable, Sized
):
    """Borrow live device bytes and N + 1 offsets inside a kernel.

    Bound the thread index by the live row count and unwrap `row(i)`
    before accessing fields. Success establishes layout through QUAL.
    Coordinates, CIGAR operations and tags still need their own checks.
    """

    var data: Span[Byte, Self.d]
    """Contiguous encoded BAM records including their length prefixes."""
    var offsets: Span[Int64, Self.o]
    """Byte boundaries for each row, including a final exclusive end offset."""

    def __len__(self) -> Int:
        """Count alignment records in the batch."""
        return max(0, len(self.offsets) - 1)

    def row(self, i: Int) -> Optional[DeviceBamView[Self.d]]:
        """Return None for an invalid index, interval, length prefix or layout
        through QUAL. Check auxiliary fields separately.
        """
        if i < 0 or i >= len(self):
            return None
        var begin = Int(self.offsets[i])
        var end = Int(self.offsets[i + 1])
        if begin < 0 or end > len(self.data) or end < 36 or begin > end - 36:
            return None
        var n = end - begin - 4
        if n > 2147483647 or _word(self.data, begin) != n:
            return None
        var body = self.data[begin + 4 : end]
        var bases = _word(body, 16)
        var seq = 32 + Int(body[8]) + 4 * (Int(body[12]) + 256 * Int(body[13]))
        var qual = seq + (bases + 1) // 2
        if qual + bases > n:
            return None
        return DeviceBamView(body, seq, qual, qual + bases)
