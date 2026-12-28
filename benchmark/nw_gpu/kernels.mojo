"""Needleman-Wunsch scoring with match +1, mismatch −1 and gap −1."""

from max.gpu import global_idx
from blazeseq import Seq, Encoding, PackedDnaView

comptime MAX_REF_LEN = 256


def nw_kernel(
    reference: ImmPointer[Byte, ImmUntrackedOrigin],
    ref_len: Int32,
    reads: Seq[Encoding.dna2n].View,
    scores: MutPointer[Int32, MutUntrackedOrigin],
):
    """One thread per read. Adjacent reads can share a packed word."""
    var tid = global_idx.x
    if tid >= len(reads):
        return
    var query = reads[tid]
    var bases = Span(unsafe_ptr=reference, length=Int(ref_len))
    if len(bases) == 40:
        scores[unsafe_offset=tid] = score[40](bases, query)
    else:
        scores[unsafe_offset=tid] = score[MAX_REF_LEN](bases, query)


@inline(.always)
def score[
    capacity: Int
](bases: Span[Byte, _], query: PackedDnaView[Encoding.dna2n, _]) -> Int32:
    # Specialize the benchmark width so the row can stay in registers.
    var n = capacity if capacity == 40 else len(bases)
    var row = Array[Int32, capacity + 1](fill=0)
    comptime for i in range(capacity + 1):
        row[i] = -Int32(i)
    for j in range(len(query)):
        var base = query[j]
        var diagonal = row[0]
        row[0] = -Int32(j + 1)
        comptime if capacity == 40:
            comptime for i in range(1, capacity + 1):
                row[i] = cell(
                    diagonal, row[i], row[i - 1], bases[i - 1] == base
                )
        else:
            for i in range(1, n + 1):
                row[i] = cell(
                    diagonal, row[i], row[i - 1], bases[i - 1] == base
                )
    return row[n]


@inline(.always)
def cell(mut diagonal: Int32, above: Int32, left: Int32, same: Bool) -> Int32:
    var aligned = diagonal + (Int32(1) if same else Int32(-1))
    diagonal = above
    return max(aligned, max(above, left) - 1)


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
