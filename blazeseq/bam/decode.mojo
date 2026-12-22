"""Checked BAM core and variable-field boundaries over a complete record."""

from blazeseq.CONSTS import simd_width
from blazeseq.utils import memchr
from blazeseq.alignment.fields import _le32, _CigarStats, CigarKind
from blazeseq.alignment.tags import _TagNames, _hex, _width
from blazeseq.alignment.record import (
    _Slice,
    _Layout,
    _Core,
    _Storage,
    AlignmentFlags,
)
from blazeseq.alignment import AlignmentHeader


def _signed(d: Span[Byte, _], p: Int) -> Int:
    var n = _le32(d, p)
    return n if n < 2147483648 else n - 4294967296


def _reference(header: AlignmentHeader, id: Int) raises -> _Slice:
    if id == -1:
        return _Slice(0, 0)
    if id < 0 or id >= len(header._locations):
        raise Error("Invalid BAM reference ID")
    return header._locations[id]


def _check_aux(
    d: Span[Byte, _], start: Int, cigar: _Slice, placeholder: Bool
) raises -> _Slice:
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
        var width = _width(kind)
        if width:
            if kind == 65 and i < len(d) and not 33 <= d[i] <= 126:
                raise Error("Invalid BAM character tag")
            i += width
        elif kind == 66:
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
                actual = _Slice(i, i + 4 * count)
            width = _width(kind)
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
            raise Error("Invalid BAM tag type")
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


def decode(
    d: Span[Byte, _], header: AlignmentHeader, strict: Bool = True
) raises -> _Layout:
    """Check the layout and mandatory fields, resolving long CIGAR eagerly."""
    if len(d) < 32:
        raise Error("Short BAM core")
    var ref_id = _signed(d, 0)
    var pos = _signed(d, 4)
    var name_end = 32 + Int(d[8])
    var op_count = Int(d[12]) + 256 * Int(d[13])
    var flags = UInt16(d[14]) | (UInt16(d[15]) << 8)
    var n = _signed(d, 16)
    var mate_id = _signed(d, 20)
    var mate_pos = _signed(d, 24)
    if pos < -1 or mate_pos < -1 or n < 0:
        raise Error("Invalid BAM position or sequence length")
    var seq = name_end + op_count * 4
    var qual = seq + (n + 1) // 2
    var aux = qual + n
    if aux > len(d) or name_end < 34 or d[name_end - 1] != 0:
        raise Error("Invalid BAM record layout")
    if not _valid_name(d[32 : name_end - 1]):
        raise Error("Invalid BAM QNAME")
    var name = _Slice(32, name_end - 1)
    if name_end == 34 and d[32] == 42:
        name.end = 32
    var cigar = _Slice(name_end, seq)
    var storage = _Storage.bam
    if aux < len(d):
        # A leading full soft clip can signal long CIGAR. Resolve the real
        # operations before any index, projection, or pileup observes the row.
        var soft_clip = op_count != 0 and _le32(d, name_end) == (n << 4) + 4
        if strict or soft_clip:
            var placeholder = (
                soft_clip and op_count == 2 and (d[name_end + 4] & 15) == 3
            )
            cigar = _check_aux(d, aux, cigar, placeholder)
        else:
            storage = .bam_pending
    var stats = _CigarStats(0, 0, 0)
    for p in range(cigar.start, cigar.end, 4):
        var op = _le32(d, p)
        var code = op & 15
        if code > 8:
            raise Error("Invalid BAM CIGAR opcode")
        stats.add(CigarKind._bam(code), op >> 4)
    if n and op_count and stats.query != n:
        raise Error("CIGAR and SEQ lengths differ")
    var scores = _Slice(qual, aux)
    if n and d[qual] == 255:
        # SAM v1 section 4.2.3 requires the entire missing field to be 0xff.
        if not _valid_scores[True](d[qual:aux]):
            raise Error("Inconsistent missing BAM quality")
        scores.end = qual
    elif not _valid_scores[False](d[qual:aux]):
        raise Error("Invalid BAM quality score")
    return _Layout(
        name,
        _reference(header, ref_id),
        cigar,
        stats,
        _reference(header, mate_id),
        _Slice(seq, qual),
        scores,
        _Slice(aux, len(d)),
        n,
        _Core(
            ref_id,
            mate_id,
            Int32(pos),
            Int32(mate_pos),
            Int32(_signed(d, 28)),
            AlignmentFlags(flags),
            d[9],
            storage,
        ),
    )
