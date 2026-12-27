"""BAM-to-BAM rewrite and stable GC filtering. Both use the CPU writer."""
from std.sys import argv
from std.time import perf_counter_ns
from max.gpu import global_idx, thread_idx, block_idx
from max.gpu.primitives import block
from max.gpu.host import DeviceContext
from blazeseq import (
    BamReader,
    BamWriter,
    DeviceBamBatch,
    DeviceBamBatchView,
    DeviceBamGather,
)
from blazeseq.io import FileReader

comptime Out = MutPointer[Int64, MutUntrackedOrigin]
comptime In = ImmPointer[Int64, ImmUntrackedOrigin]
comptime N = 65536


def select_gc(
    data: ImmPointer[Byte, ImmUntrackedOrigin],
    offsets: In,
    size: Int64,
    count: Int64,
    ranks: Out,
    totals: Out,
):
    var i = global_idx.x
    var keep = Int64(0)
    if i < Int(count):
        var batch = DeviceBamBatchView(
            Span(unsafe_ptr=data, length=Int(size)),
            Span(unsafe_ptr=offsets, length=Int(count) + 1),
        )
        if case .some(row) = batch.row(i):
            var seq = row.sequence()
            var gc = 0
            for j in range(len(seq)):
                var code = seq.code(j)
                gc += Int(code == 2 or code == 4)
            keep = Int64(len(seq) > 0 and 2 * gc >= len(seq))
        else:
            keep = -65536
    var rank = block.prefix_sum[
        dtype=DType.int64, block_size=256, exclusive=True
    ](val=keep)
    if i < Int(count):
        ranks[unsafe_offset=i] = rank if keep == 1 else -1
    if thread_idx.x == 255:
        totals[unsafe_offset=block_idx.x] = rank + keep


def scan(totals: Out, blocks: Int64, count: Out):
    var n = Int64(0)
    for i in range(Int(blocks)):
        var k = totals[unsafe_offset=i]
        if k < 0:
            count[unsafe_offset=0] = -1
            return
        totals[unsafe_offset=i] = n
        n += k
    count[unsafe_offset=0] = n


def scatter(ranks: In, totals: In, count: Int64, ids: Out):
    var i = global_idx.x
    if i < Int(count):
        var r = ranks[unsafe_offset=i]
        if r >= 0:
            ids[
                unsafe_offset=Int(totals[unsafe_offset=block_idx.x] + r)
            ] = Int64(i)


def cpu(path: String, dst: String, workers: Int, filtering: Bool) raises -> Int:
    var stream = BamReader(path, workers=workers).batches()
    var n = 0
    with BamWriter(dst, stream.header(), workers=workers) as writer:
        while case .some(var batch) = stream.next_batch():
            if filtering:
                for row in batch:
                    var seq = row.sequence()
                    var gc = 0
                    for base in seq:
                        gc += Int(base == 67 or base == 71)
                    if len(seq) > 0 and 2 * gc >= len(seq):
                        writer.write_raw(row)
                        n += 1
            else:
                writer.write_raw(batch)
                n += len(batch)
    return n


def gpu[
    filtering: Bool
](
    ctx: DeviceContext,
    path: String,
    dst: String,
    workers: Int,
    drain_each: Bool = False,
) raises -> Int:
    var stream = BamReader(path, workers=workers).device_batches(
        ctx, max_records=N
    )
    var n = 0
    with BamWriter(dst, stream.header(), workers=workers) as sink:
        var pending = stream.next_batch()
        if not pending:
            return 0
        var batch = pending.take()
        comptime if filtering:
            var gather = DeviceBamGather(ctx)
            var ids = ctx.enqueue_create_buffer[.int64](N)
            var totals = ctx.enqueue_create_buffer[.int64](256)
            var ranks = ctx.enqueue_create_buffer[.int64](N)
            var count = ctx.enqueue_create_buffer[.int64](1)
            var host = ctx.enqueue_create_host_buffer[.int64](1)
            var selected = DeviceBamBatch(
                ctx.enqueue_create_buffer[.uint8](16 * 1024 * 1024),
                ctx.enqueue_create_buffer[.int64](N + 1),
            )
            while True:
                var blocks = (batch.num_records + 255) // 256
                ctx.enqueue_function[select_gc](
                    batch.data,
                    batch.offsets,
                    Int64(batch.num_bytes),
                    Int64(batch.num_records),
                    ranks,
                    totals,
                    grid_dim=blocks,
                    block_dim=256,
                )
                ctx.enqueue_function[scan](
                    totals, Int64(blocks), count, grid_dim=1, block_dim=1
                )
                ctx.enqueue_copy(host, count)
                ctx.synchronize()
                var k = Int(host[0])
                if k < 0:
                    raise Error("Bad BAM row")
                if k:
                    ctx.enqueue_function[scatter](
                        ranks,
                        totals,
                        Int64(batch.num_records),
                        ids,
                        grid_dim=blocks,
                        block_dim=256,
                    )
                    if gather.gather_into(ctx, batch, ids, k, selected) > len(
                        selected.data
                    ):
                        raise Error("Output exceeds input window")
                    sink.write_raw(selected, ctx)
                    if drain_each:
                        sink._drain()
                    n += k
                if not stream.read_into(batch):
                    break
        else:
            while True:
                sink.write_raw(batch, ctx)
                if drain_each:
                    sink._drain()
                n += batch.num_records
                if not stream.read_into(batch):
                    break
    return n


def main() raises:
    var args = argv()
    var path = String(args[1])
    var dest = String(args[2])
    var trials = Int(String(args[3]))
    var limit = Int(String(args[4]))
    var staging = len(args) > 5 and String(args[5]) == "staging"
    print(
        "task,workers,trial,async,rows,ns,bytes" if staging else "task,workers,trial,gpu,rows,ns,bytes"
    )
    with DeviceContext() as ctx:
        for task in range(2):
            var base = dest + String(task)
            for w in [1, 4, 8, 16]:
                if limit and w != limit:
                    continue
                for trial in range(trials + 1):
                    var rows = 0
                    var times = [0, 0]
                    for j in range(2):
                        var dev = (trial + j) % 2
                        var outpath = base + String(dev) + ".bam"
                        var start = perf_counter_ns()
                        var n: Int
                        if dev or staging:
                            if task:
                                n = gpu[True](
                                    ctx, path, outpath, w, staging and dev == 0
                                )
                            else:
                                n = gpu[False](
                                    ctx, path, outpath, w, staging and dev == 0
                                )
                        else:
                            n = cpu(path, outpath, w, task == 1)
                        times[dev] = Int(perf_counter_ns() - start)
                        if j and n != rows:
                            raise Error("Record count mismatch")
                        rows = n
                    var left = FileReader(base + "0.bam")
                    var right = FileReader(base + "1.bam")
                    var size = 0
                    while True:
                        var a = left.read_bytes(1048576)
                        var b = right.read_bytes(1048576)
                        if a != b:
                            raise Error("BAM mismatch")
                        if not len(a):
                            break
                        size += len(a)
                    if trial:
                        for dev in range(2):
                            print(
                                task,
                                w,
                                trial,
                                dev,
                                rows,
                                times[dev],
                                size,
                                sep=",",
                            )
