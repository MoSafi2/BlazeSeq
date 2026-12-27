"""GPU extraction, exclusive scan and ordered compaction."""
from max.gpu import global_idx
from blazeseq import PackedDnaView, Encoding
from .cpu import K, W, WIDTH, mix

comptime U32 = MutPointer[UInt32, MutUntrackedOrigin]
comptime U64 = MutPointer[UInt64, MutUntrackedOrigin]
comptime Ends = ImmPointer[Int64, ImmUntrackedOrigin]
comptime COUNT = 0
comptime WRITE = 1
comptime STAGE = 2


def extract[
    mode: Int
](
    words: ImmPointer[UInt32, ImmUntrackedOrigin],
    word_count: Int64,
    ends: Ends,
    n: Int32,
    parts: Int32,
    offsets: U32,
    hashes: U64,
    positions: U32,
):
    var tid = global_idx.x
    if tid >= Int(n):
        return
    var row = tid // Int(parts)
    var lane = tid % Int(parts)
    var start = Int(ends[unsafe_offset=row - 1]) if row else 0
    var seq = PackedDnaView[Encoding.dna2n, _](
        Span(unsafe_ptr=words, length=Int(word_count)),
        Int(ends[unsafe_offset=row]) - start,
        start=start,
    )
    var lo = lane * len(seq) // Int(parts)
    var hi = (lane + 1) * len(seq) // Int(parts)
    var dst = start + lo
    comptime if mode == WRITE:
        dst = Int(offsets[unsafe_offset=tid])
    var emitted = 0
    var f: UInt64 = 0
    var r: UInt64 = 0
    var valid = 0
    var last = -1
    var ring = Array[UInt64, W](fill=0)
    # Own windows ending in [lo, hi). Replay one preceding window
    # to suppress repeated positions at the chunk boundary.
    for i in range(max(0, lo - WIDTH), hi):
        var b = UInt64(seq.code(i))
        if b == 4:
            valid = 0
            continue
        valid += 1
        f = ((f << 2) | b) & ((1 << (2 * K)) - 1)
        r = (r >> 2) | ((3 - b) << (2 * K - 2))
        # Fixed-size shift register. Older values lose ties.
        comptime for j in range(W - 1):
            ring[j] = ring[j + 1]
        ring[W - 1] = mix(min(f, r))
        if valid < WIDTH:
            continue
        var best = ring[0]
        var pos = i + 1 - WIDTH
        comptime for j in range(1, W):
            pos = i + 1 - WIDTH + j if ring[j] <= best else pos
            best = min(ring[j], best)
        if i < lo:
            last = pos
            continue
        if pos != last:
            comptime if mode != COUNT:
                hashes[unsafe_offset=dst + emitted] = best
                positions[unsafe_offset=dst + emitted] = UInt32(pos)
            emitted += 1
            last = pos
    comptime if mode != WRITE:
        offsets[unsafe_offset=tid] = UInt32(emitted)


comptime GROUP = 128


def local_scan(offsets: U32, totals: U32, n: Int32):
    var group = global_idx.x
    var start = group * GROUP
    if start >= Int(n):
        return
    var total: UInt32 = 0
    for i in range(start, min(start + GROUP, Int(n))):
        var count = offsets[unsafe_offset=i]
        offsets[unsafe_offset=i] = total
        total += count
    totals[unsafe_offset=group] = total


def add_prefix(offsets: U32, totals: U32, n: Int32):
    var i = global_idx.x
    if i < Int(n):
        offsets[unsafe_offset=i] += totals[unsafe_offset=i // GROUP]
    if i == 0:
        offsets[unsafe_offset=Int(n)] = totals[
            unsafe_offset=(Int(n) + GROUP - 1) // GROUP
        ]


def scan(offsets: U32, n: Int32):
    """Replace group totals by starts and append the batch total."""
    var total: UInt32 = 0
    for i in range(Int(n)):
        var size = offsets[unsafe_offset=i]
        offsets[unsafe_offset=i] = total
        total += size
    offsets[unsafe_offset=Int(n)] = total


def gather(
    ends: Ends,
    n: Int32,
    parts: Int32,
    offsets: U32,
    tmp_h: U64,
    tmp_p: U32,
    hashes: U64,
    positions: U32,
):
    var tid = global_idx.x
    if tid >= Int(n):
        return
    var row = tid // Int(parts)
    var start = Int(ends[unsafe_offset=row - 1]) if row else 0
    var length = Int(ends[unsafe_offset=row]) - start
    var src = start + (tid % Int(parts)) * length // Int(parts)
    var dst = Int(offsets[unsafe_offset=tid])
    for j in range(Int(offsets[unsafe_offset=tid + 1]) - dst):
        hashes[unsafe_offset=dst + j] = tmp_h[unsafe_offset=src + j]
        positions[unsafe_offset=dst + j] = tmp_p[unsafe_offset=src + j]
