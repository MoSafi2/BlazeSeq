"""Count aligned runs in a zero-based, half-open interval."""

from std.atomic import Atomic
from max.algorithm import parallelize
from max.gpu import global_idx
from max.gpu.host import DeviceContext, DeviceBuffer
from blazeseq import (
    AlignmentBatch,
    BamReader,
    BamView,
    DeviceBamBatch,
    DeviceBamBatchView,
)

comptime Output = MutPointer[Int64, MutUntrackedOrigin]
comptime EXCLUDE = 0x704  # unmapped, secondary, QC fail, duplicate


@fieldwise_init
struct Region(ImplicitlyCopyable):
    var tid: Int
    var first: Int
    var size: Int
    var mapq: Int
    var baseq: Int


def capacity[full: Bool](n: Int) -> Int:
    # Coverage needs a closing delta. Both reserve a final error counter.
    return n * 8 + 1 if full else n + 2


@inline(.always)
def add[shared: Bool](dst: Output, i: Int, delta: Int64):
    comptime if shared:
        # Independent counters are only read after the stream or CPU pool joins.
        _ = Atomic.fetch_add[ordering=.relaxed](dst.unsafe_offset(i), delta)
    else:
        dst[unsafe_offset=i] += delta


@inline(.always)
def interval[shared: Bool](dst: Output, left: Int, right: Int):
    # The extra element at the end closes a run touching the right boundary.
    if left < right:
        add[shared](dst, left, 1)
        add[shared](dst, right, -1)


@inline(.always)
def observe[
    shared: Bool
](dst: Output, n: Int, x: Int, base: Byte, score: Byte, reverse: Bool):
    # Column-major A, C, G, T, other, deletion, reverse, quality sum.
    var col = 4
    if base == 65:
        col = 0
    elif base == 67:
        col = 1
    elif base == 71:
        col = 2
    elif base == 84:
        col = 3
    add[shared](dst, col * n + x, 1)
    if reverse:
        add[shared](dst, 6 * n + x, 1)
    add[shared](dst, 7 * n + x, Int64(score))


def cpu_row[
    full: Bool, shared: Bool
](row: BamView, r: Region, dst: Output) raises:
    if (
        Int(row.flags().bits) & EXCLUDE
        or row.reference_id().or_else(-1) != r.tid
    ):
        return
    var start = row.start().or_else(-1)
    if (
        start < 0
        or start >= r.first + r.size
        or Int(row.mapping_quality().or_else(255)) < r.mapq
    ):
        return
    var pos = start - r.first
    comptime if full:
        var seq = row.sequence()
        var scores = row.quality().checked()
        var q = 0
        for op in row.cigar():
            var left = max(0, pos)
            var right = min(r.size, pos + op.length)
            if op.kind.consumes_reference():
                if op.kind.consumes_query():
                    for x in range(left, right):
                        var j = q + x - pos
                        var score = scores[j] if len(scores) else Byte(0)
                        if Int(score) >= r.baseq:
                            var base = seq[j] if len(seq) else Byte(78)
                            observe[shared](
                                dst,
                                r.size,
                                x,
                                base,
                                score,
                                Bool(Int(row.flags().bits) & 16),
                            )
                elif op.kind.code == 68:
                    for x in range(left, right):
                        add[shared](dst, 5 * r.size + x, 1)
                pos += op.length
            if op.kind.consumes_query():
                q += op.length
    else:
        for op in row.cigar():
            if op.kind.consumes_reference():
                if op.kind.consumes_query():
                    interval[shared](
                        dst, max(0, pos), min(r.size, pos + op.length)
                    )
                pos += op.length


def cpu_group[
    full: Bool
](batches: List[AlignmentBatch], r: Region, dst: Output, workers: Int):
    def process(i: Int) {imm}:
        try:
            for row in batches[i]:
                cpu_row[full, True](row, r, dst)
        except:
            add[True](dst, capacity[full](r.size) - 1, 1)

    parallelize(process, len(batches), min(len(batches), workers))


def cpu[
    full: Bool
](path: String, r: Region, workers: Int) raises -> List[Int64]:
    var counts = List[Int64](length=capacity[full](r.size), fill=0)
    var ptr = counts.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
    var reader = BamReader(path, workers=workers)
    if workers == 1:
        while case .some(row) = reader.next_view():
            cpu_row[full, False](row, r, ptr)
    else:
        var stream = reader^.batches(max_records=1024)
        var group = List[AlignmentBatch]()
        while case .some(var batch) = stream.next_batch():
            group.append(batch^)
            if len(group) >= workers * 2:
                cpu_group[full](group, r, ptr, workers)
                group.clear()
        if len(group):
            cpu_group[full](group, r, ptr, workers)
    return counts^


def aggregate[
    full: Bool, lanes: Int
](
    data: ImmPointer[Byte, ImmUntrackedOrigin],
    offsets: ImmPointer[Int64, ImmUntrackedOrigin],
    size: Int64,
    count: Int64,
    tid: Int64,
    first: Int64,
    width: Int64,
    mapq: Int64,
    baseq: Int64,
    dst: Output,
):
    comptime assert lanes > 0 and (full or lanes == 1)
    var i = global_idx.x // lanes
    var lane = global_idx.x % lanes
    if i >= Int(count):
        return
    var rows = DeviceBamBatchView(
        Span(unsafe_ptr=data, length=Int(size)),
        Span(unsafe_ptr=offsets, length=Int(count) + 1),
    )
    var n = Int(width)
    guard case .some(row) = rows.row(i) else:
        add[True](dst, capacity[full](n) - 1, 1)
        return
    if Int(row.flags().bits) & EXCLUDE or row.reference_id() != Int(tid):
        return
    var pos = row.start() - Int(first)
    if (
        row.start() < 0
        or pos >= n
        or Int(row.mapping_quality().or_else(255)) < Int(mapq)
    ):
        return
    guard case .some(ops) = row.cigar() else:
        add[True](dst, capacity[full](n) - 1, 1)
        return
    comptime if full:
        guard case .some(scores) = row.quality() else:
            add[True](dst, capacity[full](n) - 1, 1)
            return
        var seq = row.sequence()
        var q = 0
        for k in range(len(ops)):
            var op = ops[k]
            if op.kind.consumes_reference():
                var left = max(0, pos) + lane
                var right = min(n, pos + op.length)
                if op.kind.consumes_query():
                    for x in range(left, right, lanes):
                        var j = q + x - pos
                        var score = scores[j] if len(scores) else Byte(0)
                        if Int(score) >= Int(baseq):
                            var base = seq[j] if len(seq) else Byte(78)
                            observe[True](
                                dst,
                                n,
                                x,
                                base,
                                score,
                                Bool(Int(row.flags().bits) & 16),
                            )
                elif op.kind.code == 68:
                    for x in range(left, right, lanes):
                        add[True](dst, 5 * n + x, 1)
                pos += op.length
            if op.kind.consumes_query():
                q += op.length
    else:
        for j in range(len(ops)):
            var op = ops[j]
            if op.kind.consumes_reference():
                if op.kind.consumes_query():
                    interval[True](dst, max(0, pos), min(n, pos + op.length))
                pos += op.length


def launch[
    full: Bool, lanes: Int
](
    ctx: DeviceContext,
    batch: DeviceBamBatch,
    r: Region,
    dst: DeviceBuffer[.int64],
) raises:
    ctx.enqueue_function[aggregate[full, lanes]](
        batch.data,
        batch.offsets,
        Int64(batch.num_bytes),
        Int64(batch.num_records),
        Int64(r.tid),
        Int64(r.first),
        Int64(r.size),
        Int64(r.mapq),
        Int64(r.baseq),
        dst,
        grid_dim=(batch.num_records * lanes + 127) // 128,
        block_dim=128,
    )


def gpu[
    full: Bool, lanes: Int
](
    ctx: DeviceContext,
    path: String,
    r: Region,
    workers: Int,
    gpu_framing: Bool = False,
) raises -> List[Int64]:
    var stream = BamReader(path, workers=workers).device_batches(
        ctx, gpu_framing=gpu_framing
    )
    var dst = ctx.enqueue_create_buffer[.int64](capacity[full](r.size))
    dst.enqueue_fill(0)
    var pending = stream.next_batch()
    if pending:
        var batch = pending.take()
        while True:
            launch[full, lanes](ctx, batch, r, dst)
            if not stream.read_into(batch):
                break
    var counts = List[Int64](length=len(dst), fill=0)
    ctx.enqueue_copy(counts, dst)
    ctx.synchronize()
    return counts^


def finish[full: Bool](mut counts: List[Int64], r: Region) raises:
    if counts[len(counts) - 1]:
        raise Error("Invalid BAM record")
    comptime if not full:
        for i in range(1, r.size):
            counts[i] += counts[i - 1]
