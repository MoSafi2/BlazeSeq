"""Checked BAM core and variable-field boundaries over a complete record."""

from std.os import abort

from blazeseq.CONSTS import simd_width
from blazeseq.alignment.fields import (
    AlignmentSequence,
    BAM,
    CigarKind,
    _CigarStats,
    _le32,
)
from blazeseq.alignment.record import AlignmentFlags, _Core, _Layout
from blazeseq.alignment.tags import AlignmentTags, _TagNames, _hex, _width
from blazeseq.bam.fields import _BamCigar, _BamQuality
from blazeseq.io import ByteRange
from blazeseq.utils import memchr


@fieldwise_init
struct _BamBounds(ImplicitlyCopyable):
    """Physical field starts in a body checked through QUAL."""

    # Fields
    # The body fits in a signed 32-bit block_size. Validate offsets in Int
    # before narrowing and widen again for indexing and CIGAR arithmetic.
    var cigar: UInt32
    var seq: UInt32
    var qual: UInt32
    var aux: UInt32

    # Factory methods
    @staticmethod
    @inline(.always)
    def scan(d: Span[Byte, _]) raises -> Self:
        # BamReader._next_body has already checked the 32-byte core.
        var cigar = 32 + Int(d[8])
        var count = Int(d[12]) + 256 * Int(d[13])
        var n = _signed(d, 16)
        if n < 0:
            raise Error("Invalid BAM position or sequence length")
        var seq = cigar + 4 * count
        var qual = seq + (n + 1) // 2
        var aux = qual + n
        if aux > len(d):
            raise Error("Invalid BAM record layout")
        return Self(UInt32(cigar), UInt32(seq), UInt32(qual), UInt32(aux))

    # Public methods
    @inline(.always)
    def sequence_length(self) -> Int:
        return Int(self.aux) - Int(self.qual)

    def sequence[
        o: ImmOrigin
    ](self, data: Span[Byte, o]) -> AlignmentSequence[o, BAM]:
        return AlignmentSequence[o, BAM](
            data[Int(self.seq) : Int(self.qual)], self.sequence_length()
        )

    def quality[o: ImmOrigin](self, data: Span[Byte, o]) -> _BamQuality[o]:
        return _BamQuality(data[Int(self.qual) : Int(self.aux)])

    def cigar_view[
        o: ImmOrigin
    ](self, data: Span[Byte, o]) raises -> _BamCigar[o]:
        var cigar = self.logical_cigar[False](data)
        return _BamCigar(cigar.get(data), self.sequence_length())

    def tags[
        o: ImmOrigin
    ](self, data: Span[Byte, o]) raises -> AlignmentTags[o]:
        _ = self.logical_cigar[True](data)
        return AlignmentTags(_checked=data[Int(self.aux) :], packed=True)

    def name(self, d: Span[Byte, _]) raises -> ByteRange:
        var end = Int(self.cigar) - 1
        if end < 33 or d[end] != 0:
            raise Error("Invalid BAM record layout")
        if not _valid_name(d[32:end]):
            raise Error("Invalid BAM QNAME")
        if end == 33 and d[32] == 42:
            return ByteRange(32, 32)
        return ByteRange(32, end)

    @inline(.always)
    def logical_cigar[full: Bool](self, d: Span[Byte, _]) raises -> ByteRange:
        var cigar = ByteRange(Int(self.cigar), Int(self.seq))
        var aux = Int(self.aux)
        if aux < len(d):
            var placeholder = self._placeholder(d)
            if full or placeholder:
                return _check_aux(d, aux, cigar, placeholder)
        return cigar

    @inline(.always)
    def core(self, d: Span[Byte, _]) -> _Core:
        # Both framers reject short records. Restate that invariant here
        # so a single-field accessor can discard unrelated core reads.
        if len(d) < 32:
            abort("Internal error: incomplete BAM core")
        return _Core(
            _signed(d, 0),
            _signed(d, 20),
            Int32(_signed(d, 4)),
            Int32(_signed(d, 24)),
            Int32(_signed(d, 28)),
            AlignmentFlags(UInt16(d[14]) | (UInt16(d[15]) << 8)),
            d[9],
        )

    @inline(.always)
    def checked(
        self,
        d: Span[Byte, _],
        core: _Core,
        reference: ByteRange,
        mate: ByteRange,
    ) raises -> _Layout:
        _check_id(core.ref_id, reference)
        _check_id(core.mate_id, mate)
        _check_position(Int(core.pos))
        _check_position(Int(core.mate_pos))
        var name = self.name(d)
        var cigar = self.logical_cigar[True](d)
        var qual = Int(self.qual)
        var aux = Int(self.aux)
        var stats = _cigar_stats(cigar.get(d), aux - qual)
        var scores = ByteRange(qual, qual + _score_count(d[qual:aux]))
        return _Layout(
            name,
            reference,
            cigar,
            stats,
            mate,
            ByteRange(Int(self.seq), qual),
            scores,
            aux,
            core,
        )

    # Private helpers
    @inline(.always)
    def _placeholder(self, d: Span[Byte, _]) -> Bool:
        var start = Int(self.cigar)
        return (
            Int(self.seq) - start == 8
            and _le32(d, start) == (self.sequence_length() << 4) + 4
            and (d[start + 4] & 15) == 3
        )


@inline(.always)
def _body_size(n: Int, maximum: Int) raises -> Int:
    if n < 32 or n > 2147483647:
        raise Error("Invalid BAM record size")
    if n > maximum:
        raise Error("BAM field exceeds capacity")
    return n


@inline(.always)
def _signed(d: Span[Byte, _], p: Int) -> Int:
    var n = _le32(d, p)
    return n if n < 2147483648 else n - 4294967296


def _check_aux(
    d: Span[Byte, _], start: Int, cigar: ByteRange, placeholder: Bool
) raises -> ByteRange:
    var actual = cigar
    var names = _TagNames()
    var i = start
    while i < len(d):
        if len(d) - i < 3:
            raise Error("Truncated BAM tag")
        names.add(d[i], d[i + 1])
        var cg = placeholder and d[i] == 67 and d[i + 1] == 71
        var kind = d[i + 2]
        i += 3
        if cg and kind != 66:
            raise Error("Expected CG:B,I for BAM CIGAR placeholder")
        if kind == 66:
            if len(d) - i < 5:
                raise Error("Truncated BAM array")
            kind = d[i]
            var count = _le32(d, i + 1)
            i += 5
            if cg:
                if kind != 73 or count == 0:
                    raise Error(
                        "Expected nonempty CG:B,I for BAM CIGAR placeholder"
                    )
                actual = ByteRange(i, i + 4 * count)
            var width = _width(kind)
            if width == 0 or kind == 65 or kind == 100:
                raise Error("Invalid BAM tag type")
            i += width * count
        elif kind == 90 or kind == 72:  # Z, H
            var value = i
            i = memchr(d, 0, value)
            if i < 0:
                raise Error("Unterminated BAM tag")
            if kind == 72:
                _hex(d[value:i])
            i += 1
        else:
            var width = _width(kind)
            if not width:
                raise Error("Invalid BAM tag type")
            if kind == 65 and i < len(d) and not 33 <= d[i] <= 126:
                raise Error("Invalid BAM character tag")
            i += width
        if i > len(d):
            raise Error("Truncated BAM tag payload")
    return actual


@inline(.always)
def _valid_name(name: Span[Byte, _]) -> Bool:
    # Short QNAMEs often fit one 16-byte vector plus a few trailing bytes.
    # Load only complete vectors, excluding the terminator and CIGAR.
    comptime width = 16
    var i = 0
    while i + width <= len(name):
        var v = name.unsafe_ptr().unsafe_load[width=width](i)
        if (v.lt(33) | v.gt(126) | v.eq(64)).reduce_or():
            return False
        i += width
    for ch in name[i:]:
        if ch < 33 or ch > 126 or ch == 64:
            return False
    return True


@inline(.always)
def _valid_scores[missing: Bool](scores: Span[Byte, _]) -> Bool:
    var i = 0
    while i + simd_width <= len(scores):
        var v = scores.unsafe_ptr().unsafe_load[width=simd_width](i)
        comptime if missing:
            if v.ne(255).reduce_or():
                return False
        else:
            if v.gt(93).reduce_or():
                return False
        i += simd_width
    for score in scores[i:]:
        comptime if missing:
            if score != 255:
                return False
        else:
            if score > 93:
                return False
    return True


@inline(.always)
def _score_count(scores: Span[Byte, _]) raises -> Int:
    if len(scores) and scores[0] == 255:
        if not _valid_scores[True](scores):
            raise Error("Inconsistent missing BAM quality")
        return 0
    if not _valid_scores[False](scores):
        raise Error("Invalid BAM quality score")
    return len(scores)


@inline(.always)
def _cigar_stats(data: Span[Byte, _], n: Int) raises -> _CigarStats:
    var stats = _CigarStats(0, 0, 0)
    for p in range(0, len(data), 4):
        var op = _le32(data, p)
        var code = op & 15
        if code > 8:
            raise Error("Invalid BAM CIGAR opcode")
        stats.add(CigarKind._bam(code), op >> 4)
    if n and stats.count and stats.query != n:
        raise Error("CIGAR and SEQ lengths differ")
    return stats


def _check_position(pos: Int) raises:
    if pos < -1:
        raise Error("Invalid BAM position or sequence length")


def _check_id(id: Int, name: ByteRange) raises:
    # Every reference in a validated BAM dictionary has a nonempty name.
    # An out-of-range ID keeps its original value and an empty slice on copy.
    if id != -1 and name.start == name.end:
        raise Error("Invalid BAM reference ID")
