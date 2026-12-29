"""Portable, speculative BAM framing. A window starts at a known record boundary."""
from max.gpu import global_idx, thread_idx, block_idx
from max.gpu.primitives import block
from max.gpu.host import DeviceContext, DeviceBuffer, HostBuffer
from .device import DeviceBamBatch
from blazeseq.CONSTS import MAX_CAPACITY

comptime TILE = 8192
"""Number of threads per BAM gather tile."""
comptime BLOCK = 256
"""Maximum uncompressed payload per BGZF block in bytes."""
comptime Data = ImmPointer[Byte, ImmUntrackedOrigin]
comptime In = ImmPointer[Int64, ImmUntrackedOrigin]
comptime Out = MutPointer[Int64, MutUntrackedOrigin]


@inline(.always)
def word(data: Data, p: Int) -> Int:
    var v = 0
    comptime for j in range(4):
        v |= Int(data[unsafe_offset=p + j]) << (8 * j)
    return v


@inline(.always)
def advance[
    probe: Bool
](data: Data, p: Int, n: Int, refs: Int, maximum: Int = MAX_CAPACITY) -> Int:
    # -1 is invalid, 0 is an incomplete terminal record.
    if n - p < 4:
        return 0
    var length = word(data, p)
    if length < 32 or length > min(maximum, 2147483647):
        return -1
    var end = p + 4 + length
    if end > n:
        return 0
    var body = p + 4
    var name = Int(data[unsafe_offset=body + 8])
    var ops = word(data, body + 12) & 65535
    var bases = word(data, body + 16)
    if 32 + name + 4 * ops + (bases + 1) // 2 + bases > length:
        return -1
    comptime if probe:
        # Only heuristics. The exact walk never rejects an unusual name/ID.
        if name < 2 or data[unsafe_offset=body + 31 + name] != 0:
            return -1
        # Zero-filled tags can resemble two consecutive short records.
        # Probe both IDs and the first QNAME byte before trusting a split.
        var first = data[unsafe_offset=body + 32]
        if first < 33 or first > 126:
            return -1
        var mate = word(data, body + 20)
        if mate != 0xFFFFFFFF and mate >= refs:
            return -1
        var tid = word(data, body)
        if tid != 0xFFFFFFFF and tid >= refs:
            return -1
    return end


def anchors[
    hinted: Bool
](data: Data, n: Int64, refs: Int64, starts: Out, hints: In, count: Int64):
    var tile = block_idx.x
    if tile == 0:
        if thread_idx.x == 0:
            starts[unsafe_offset=0] = 0
        return
    var origin = tile * TILE
    var stop = Int(n)
    comptime if hinted:
        origin = Int(hints[unsafe_offset=tile])
        # Adjacent probes must never claim the same record.
        if tile + 1 < Int(count):
            stop = Int(hints[unsafe_offset=tile + 1])
    var p = origin + thread_idx.x * 2
    var candidate = -1
    for j in range(2):
        var pos = p + j
        if pos < stop:
            var q = advance[True](data, pos, Int(n), Int(refs))
            if q > 0 and (
                q == Int(n) or advance[True](data, q, Int(n), Int(refs)) > 0
            ):
                candidate = pos
                break
    var best = block.min[block_size=BLOCK](
        Int32(candidate if candidate >= 0 else Int(n))
    )
    if thread_idx.x == 0:
        starts[unsafe_offset=tile] = Int64(best) if Int(best) < Int(
            n
        ) else Int64(-1)


@inline(.always)
def boundary(starts: In, i: Int, tiles: Int, n: Int) -> Int:
    for j in range(i + 1, tiles):
        if starts[unsafe_offset=j] >= 0:
            return Int(starts[unsafe_offset=j])
    return n


def walk[
    local: Bool
](
    data: Data,
    size: Int64,
    tiles: Int64,
    starts: In,
    ranks: Out,
    totals: Out,
    info: Out,
    counts: Out,
    maximum: Int64,
):
    var i = global_idx.x
    var n = Int(size)
    var count = Int64(0)
    if i < Int(tiles) and starts[unsafe_offset=i] >= 0:
        var p = Int(starts[unsafe_offset=i])
        var end = boundary(starts, i, Int(tiles), n)
        while p < end:
            var q = advance[False](data, p, n, 0, Int(maximum))
            if q == 0 and end == n:
                break
            if q <= 0 or q > end:
                # A negative block total requests exact recovery.
                count = -(Int64(1) << 40)
                break
            p = q
            count += 1
        if end == n:
            info[unsafe_offset=1] = Int64(p)
    var rank = block.prefix_sum[
        dtype=DType.int64, block_size=BLOCK, exclusive=True
    ](val=count)
    if i < Int(tiles):
        ranks[unsafe_offset=i] = rank
        comptime if local:
            # Offsets are otherwise unused until emission. Keep raw segment
            # counts so recovery need not revisit valid chains.
            counts[unsafe_offset=i] = count
    if thread_idx.x == BLOCK - 1:
        totals[unsafe_offset=block_idx.x] = rank + count


def repair(
    data: Data,
    n: Int,
    tiles: Int,
    starts: Out,
    ranks: Out,
    counts: In,
    info: Out,
    maximum: Int64,
) -> Int64:
    # Called by one thread after a failed walk. Tile 0 starts at byte zero.
    # Induction: each surviving start was reached by the chain to its left.
    var total = Int64(0)
    var i = 0
    while i < tiles:
        if starts[unsafe_offset=i] < 0:
            i += 1
            continue
        ranks[unsafe_offset=i] = total
        var valid = counts[unsafe_offset=i]
        if valid >= 0:
            total += valid
            i += 1
            continue

        # Only the failed chain is read again. Skip guesses strictly inside
        # an exact record, even when several false guesses agree with each other.
        var p = Int(starts[unsafe_offset=i])
        i += 1
        while True:
            while i < tiles and starts[unsafe_offset=i] < Int64(p):
                starts[unsafe_offset=i] = -1
                i += 1
            if i < tiles and starts[unsafe_offset=i] == Int64(p):
                break
            var q = advance[False](data, p, n, 0, Int(maximum))
            if q < 0:
                # Preserve the verified prefix for streaming callers.
                info[unsafe_offset=2] = -1
                info[unsafe_offset=1] = Int64(p)
                for j in range(i, tiles):
                    starts[unsafe_offset=j] = -1
                return total
            if q == 0:
                # The last record is incomplete (or p == n). No anchor in
                # its suffix is reachable. Replace the speculative tail.
                info[unsafe_offset=1] = Int64(p)
                for j in range(i, tiles):
                    starts[unsafe_offset=j] = -1
                return total
            p = q
            total += 1
    return total


def bases[
    local: Bool
](
    data: Data,
    size: Int64,
    groups: Int64,
    totals: Out,
    info: Out,
    offsets: Out,
    tiles: Int64,
    starts: Out,
    ranks: Out,
    maximum: Int64,
):
    var count = Int64(0)
    info[unsafe_offset=2] = 0
    for i in range(Int(groups)):
        var v = totals[unsafe_offset=i]
        if v < 0:
            comptime if local:
                info[unsafe_offset=2] = 1
                count = repair(
                    data,
                    Int(size),
                    Int(tiles),
                    starts,
                    ranks,
                    offsets,
                    info,
                    maximum,
                )
                # Repaired ranks are global rather than block-relative.
                for j in range(Int(groups)):
                    totals[unsafe_offset=j] = 0
                break
            # Discard all guesses, including the speculative carry boundary.
            info[unsafe_offset=2] = 1
            var p = 0
            count = 0
            while p < Int(size):
                var q = advance[False](data, p, Int(size), 0)
                if q < 0:
                    info[unsafe_offset=0] = -1
                    return
                if q == 0:
                    break
                offsets[unsafe_offset=Int(count)] = Int64(p)
                count += 1
                p = q
            info[unsafe_offset=1] = Int64(p)
            break
        totals[unsafe_offset=i] = count
        count += v
    offsets[unsafe_offset=Int(count)] = info[unsafe_offset=1]
    info[unsafe_offset=0] = count


def emit[
    local: Bool
](
    data: Data,
    size: Int64,
    tiles: Int64,
    starts: In,
    ranks: In,
    totals: In,
    info: In,
    offsets: Out,
):
    var i = global_idx.x
    comptime if local:
        if info[unsafe_offset=0] < 0:
            return
    else:
        if info[unsafe_offset=2]:
            return
    if i >= Int(tiles) or starts[unsafe_offset=i] < 0:
        return
    var p = Int(starts[unsafe_offset=i])
    var end = min(
        boundary(starts, i, Int(tiles), Int(size)), Int(info[unsafe_offset=1])
    )
    var k = Int(totals[unsafe_offset=block_idx.x] + ranks[unsafe_offset=i])
    # Only verified, immutable chains reach here.
    while p < end:
        offsets[unsafe_offset=k] = Int64(p)
        p += 4 + word(data, p)
        k += 1


def _finish(offsets: In, info: Out, limit: Int64):
    # A split defers any later layout error until that suffix is read.
    if info[unsafe_offset=0] > limit:
        info[unsafe_offset=0] = limit
        info[unsafe_offset=1] = offsets[unsafe_offset=Int(limit)]
        info[unsafe_offset=2] = 0


struct Scratch(Movable):
    var starts: DeviceBuffer[.int64]
    var ranks: DeviceBuffer[.int64]
    var totals: DeviceBuffer[.int64]
    var info: DeviceBuffer[.int64]
    var host: HostBuffer[.int64]

    def __init__(out self, ctx: DeviceContext, n: Int, extra: Int = 0) raises:
        var tiles = (n + TILE - 1) // TILE
        tiles += extra
        self.starts = ctx.enqueue_create_buffer[.int64](tiles)
        self.ranks = ctx.enqueue_create_buffer[.int64](tiles)
        self.totals = ctx.enqueue_create_buffer[.int64](
            (tiles + BLOCK - 1) // BLOCK
        )
        self.info = ctx.enqueue_create_buffer[.int64](3)
        self.host = ctx.enqueue_create_host_buffer[.int64](3)

    def enqueue[
        hinted: Bool = False, local: Bool = False
    ](
        self,
        ctx: DeviceContext,
        batch: DeviceBamBatch,
        n: Int,
        refs: Int,
        probes: Int = 0,
        maximum: Int = MAX_CAPACITY,
        limit: Int = 0,
    ) raises:
        var tiles = probes if hinted else (n + TILE - 1) // TILE
        var groups = (tiles + BLOCK - 1) // BLOCK
        if (
            (local and tiles > len(batch.offsets))
            or tiles <= 0
            or n <= 0
            or n > len(batch.data)
            or n // 36 >= len(batch.offsets)
            or tiles > len(self.starts)
        ):
            raise Error("Invalid framing capacity")
        ctx.enqueue_function[anchors[hinted]](
            batch.data,
            Int64(n),
            Int64(refs),
            self.starts,
            self.ranks,
            Int64(tiles),
            grid_dim=tiles,
            block_dim=BLOCK,
        )
        ctx.enqueue_function[walk[local]](
            batch.data,
            Int64(n),
            Int64(tiles),
            self.starts,
            self.ranks,
            self.totals,
            self.info,
            batch.offsets,
            Int64(maximum),
            grid_dim=groups,
            block_dim=BLOCK,
        )
        ctx.enqueue_function[bases[local]](
            batch.data,
            Int64(n),
            Int64(groups),
            self.totals,
            self.info,
            batch.offsets,
            Int64(tiles),
            self.starts,
            self.ranks,
            Int64(maximum),
            grid_dim=1,
            block_dim=1,
        )
        ctx.enqueue_function[emit[local]](
            batch.data,
            Int64(n),
            Int64(tiles),
            self.starts,
            self.ranks,
            self.totals,
            self.info,
            batch.offsets,
            grid_dim=groups,
            block_dim=BLOCK,
        )
        if limit and limit < n // 36:
            ctx.enqueue_function[_finish](
                batch.offsets, self.info, Int64(limit), grid_dim=1, block_dim=1
            )
        ctx.enqueue_copy(self.host, self.info)
