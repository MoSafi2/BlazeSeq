"""Needleman-Wunsch scoring with match +1, mismatch −1 and gap −1."""

from max.gpu import global_idx
from blazeseq import PackedDnaView, Encoding

comptime MAX_REF_LEN = 256


def nw_kernel(
    reference: ImmPointer[Byte, ImmUntrackedOrigin],
    ref_len: Int32,
    words: ImmPointer[UInt32, ImmUntrackedOrigin],
    word_count: Int64,
    ends: ImmPointer[Int64, ImmUntrackedOrigin],
    count: Int32,
    scores: MutPointer[Int32, MutUntrackedOrigin],
):
    """One thread per read. Adjacent reads can share a packed word."""
    var tid = global_idx.x
    if tid >= Int(count):
        return
    var offsets = Span(unsafe_ptr=ends, length=Int(count))
    var start = Int(offsets[tid - 1]) if tid else 0
    var query = PackedDnaView[Encoding.dna2n, _](
        Span(unsafe_ptr=words, length=Int(word_count)),
        Int(offsets[tid]) - start,
        start=start,
    )
    var bases = Span(unsafe_ptr=reference, length=Int(ref_len))
    # Specialize the common 40-base reference so the compiler can
    # keep the DP row in registers. Preserve the general reference path.
    if len(bases) == 40:
        var cells = Array[Int32, 41](fill=0)
        comptime for k in range(41):
            cells[k] = -Int32(k)
        for t in range(len(query)):
            var q = query[t]
            var prev = cells[0]
            cells[0] = -Int32(t + 1)
            comptime for k in range(1, 41):
                var old = cells[k]
                var diag = prev + (Int32(1) if bases[k - 1] == q else Int32(-1))
                cells[k] = max(diag, max(old, cells[k - 1]) - 1)
                prev = old
        scores[unsafe_offset=tid] = cells[40]
        return
    # Keep one row. Save the diagonal before overwriting each cell.
    var row = Array[Int32, MAX_REF_LEN + 1](fill=0)
    for i in range(len(bases) + 1):
        row[i] = -Int32(i)
    for j in range(len(query)):
        var base = query[j]
        var diagonal = row[0]
        row[0] = -Int32(j + 1)
        for i in range(1, len(bases) + 1):
            var above = row[i]
            var score = diagonal + (
                Int32(1) if bases[i - 1] == base else Int32(-1)
            )
            row[i] = max(score, max(above, row[i - 1]) - 1)
            diagonal = above
    scores[unsafe_offset=tid] = row[len(bases)]


def needleman_wunsch_cpu(
    reference: String, query_bytes: Span[Byte, _]
) -> Int32:
    """Host-side NW taking a raw byte span for the query (avoids String null-terminator issues).
    """
    var r_len = reference.byte_length()
    var q_len = len(query_bytes)
    var match_score: Int32 = 1
    var mismatch_score: Int32 = -1
    var gap_score: Int32 = -1
    var dp_prev = List[Int32](capacity=r_len + 1)
    var dp_curr = List[Int32](capacity=r_len + 1)
    for i in range(r_len + 1):
        dp_prev.append(gap_score * Int32(i))
    for _ in range(r_len + 1):
        dp_curr.append(Int32(0))

    var ref_bytes = reference.as_bytes()
    for j in range(1, q_len + 1):
        dp_curr[0] = gap_score * Int32(j)
        for i in range(1, r_len + 1):
            var im1 = i - 1
            var diag: Int32 = dp_prev[im1]
            if ref_bytes[im1] == query_bytes[j - 1]:
                diag += match_score
            else:
                diag += mismatch_score
            var del_score: Int32 = dp_prev[i] + gap_score
            var ins_score: Int32 = dp_curr[im1] + gap_score
            var best = diag
            if del_score > best:
                best = del_score
            if ins_score > best:
                best = ins_score
            dp_curr[i] = best
        var tmp = dp_prev^
        dp_prev = dp_curr^
        dp_curr = tmp^
    return dp_prev[r_len]
