"""Compare identical ordered field results, both resident and from BAM."""
from std.sys import argv
from std.time import perf_counter_ns
from max.gpu import global_idx
from max.gpu.host import DeviceContext, DeviceBuffer
from blazeseq import (
    BamReader,
    BamView,
    AlignmentBatch,
    DeviceBamBatch,
    DeviceBamBatchView,
    DeviceBamView,
)
from bam_workloads import keep, reference

comptime INVALID = UInt64.max


def cpu_value[task: Int](r: BamView) raises -> UInt64:
    comptime if task < 3:
        return UInt64(reference[task](r))
    elif task == 3:
        var total = UInt64(0)
        for q in r.quality():
            total += UInt64(q)
        return total
    else:
        var tag = r.tag("NM")
        if not tag:
            return 0
        return UInt64(tag.value().as_int() + 2147483649)


def device_value[task: Int](r: DeviceBamView) -> UInt64:
    comptime if task == 0:
        return UInt64(
            keep(Int(r.flags().bits), Int(r.mapping_quality().or_else(255)))
        )
    elif task == 1:
        var seq = r.sequence()
        var gc = UInt32(0)
        for i in range(len(seq)):
            var code = seq.code(i)
            gc += UInt32(code == 2 or code == 4)
        return UInt64(gc)
    elif task == 2:
        guard case .some(ops) = r.cigar() else:
            return INVALID
        var total = UInt32(0)
        for i in range(len(ops)):
            var op = ops[i]
            if op.kind.code == 77 or op.kind.code == 61 or op.kind.code == 88:
                total += UInt32(op.length)
        return UInt64(total)
    elif task == 3:
        guard case .some(scores) = r.quality() else:
            return INVALID
        var total = UInt64(0)
        for i in range(len(scores)):
            total += UInt64(scores[i])
        return total
    else:
        guard case .some(tag) = r.tag(78, 77) else:
            return INVALID
        if not tag.found():
            return 0
        guard case .some(value) = tag.as_int() else:
            return INVALID
        return UInt64(value + 2147483649)


def evaluate[
    task: Int
](
    data: ImmPointer[Byte, ImmUntrackedOrigin],
    offsets: ImmPointer[Int64, ImmUntrackedOrigin],
    size: Int64,
    count: Int64,
    out_data: MutPointer[UInt64, MutUntrackedOrigin],
    base: Int64,
):
    var i = global_idx.x
    if i < Int(count):
        var batch = DeviceBamBatchView(
            Span(unsafe_ptr=data, length=Int(size)),
            Span(unsafe_ptr=offsets, length=Int(count) + 1),
        )
        var dst = Int(base) + i
        guard case .some(row) = batch.row(i) else:
            out_data[unsafe_offset=dst] = INVALID
            return
        out_data[unsafe_offset=dst] = device_value[task](row)


def launch[
    task: Int
](
    ctx: DeviceContext,
    batch: DeviceBamBatch,
    output: DeviceBuffer[.uint64],
    mut pos: Int,
) raises:
    if batch.num_records > len(output) - pos:
        raise Error("Extra GPU records")
    ctx.enqueue_function[evaluate[task]](
        batch.data,
        batch.offsets,
        Int64(batch.num_bytes),
        Int64(batch.num_records),
        output,
        Int64(pos),
        grid_dim=(batch.num_records + 127) // 128,
        block_dim=128,
    )
    pos += batch.num_records


def cpu[task: Int](path: String, workers: Int, mut output: List[UInt64]) raises:
    output.clear()
    var reader = BamReader(path, workers=workers)
    while case .some(row) = reader.next_view():
        output.append(cpu_value[task](row))


def gpu[
    task: Int
](
    ctx: DeviceContext,
    path: String,
    workers: Int,
    output: DeviceBuffer[.uint64],
) raises:
    var stream = BamReader(path, workers=workers).device_batches(ctx)
    var pending = stream.next_batch()
    var pos = 0
    if pending:
        var batch = pending.take()
        while True:
            launch[task](ctx, batch, output, pos)
            if not stream.read_into(batch):
                break
    if pos != len(output):
        raise Error("Missing GPU records")


def measure[
    task: Int
](
    ctx: DeviceContext,
    path: String,
    trials: Int,
    host: List[AlignmentBatch],
    device: List[DeviceBamBatch],
    only: Int,
) raises:
    var expected = List[UInt64]()
    cpu[task](path, 1, expected)
    var n = len(expected)
    var actual = List[UInt64](capacity=n)
    var results = ctx.enqueue_create_buffer[.uint64](n)
    var downloaded = ctx.enqueue_create_host_buffer[.uint64](n)
    ctx.synchronize()
    for trial in range(trials + 1):
        actual.clear()
        var start = perf_counter_ns()
        for i in range(len(host)):
            for row in host[i]:
                actual.append(cpu_value[task](row))
        var elapsed = perf_counter_ns() - start
        if actual != expected:
            raise Error("Resident CPU mismatch")
        if trial:
            print(task, "resident_cpu", 1, trial, n, elapsed, sep=",")
        var pos = 0
        start = perf_counter_ns()
        for i in range(len(device)):
            launch[task](ctx, device[i], results, pos)
        ctx.synchronize()
        elapsed = perf_counter_ns() - start
        ctx.enqueue_copy(downloaded, results)
        ctx.synchronize()
        if pos != n or downloaded.as_span() != expected[:]:
            raise Error("Resident GPU mismatch, task ", task)
        if trial:
            print(task, "resident_gpu", 0, trial, n, elapsed, sep=",")
    for j in range(4):
        var workers = [1, 4, 8, 16][j]
        if only and workers != only:
            continue
        for trial in range(trials + 1):
            for k in range(2):
                var use_gpu = (trial + k) % 2 == 1
                var start = perf_counter_ns()
                if use_gpu:
                    gpu[task](ctx, path, workers, results)
                    ctx.enqueue_copy(downloaded, results)
                    ctx.synchronize()
                else:
                    cpu[task](path, workers, actual)
                var elapsed = perf_counter_ns() - start
                if use_gpu:
                    if downloaded.as_span() != expected[:]:
                        raise Error("GPU file mismatch, task ", task)
                elif actual != expected:
                    raise Error("CPU file mismatch, task ", task)
                if trial:
                    print(
                        task,
                        "gpu" if use_gpu else "cpu",
                        workers,
                        trial,
                        n,
                        elapsed,
                        sep=",",
                    )


def main() raises:
    var args = argv()
    if len(args) != 4:
        raise Error("path.bam trials workers (0 for all)")
    var path = String(args[1])
    var trials = Int(String(args[2]))
    var only = Int(String(args[3]))
    if trials < 1 or (
        only != 0 and only != 1 and only != 4 and only != 8 and only != 16
    ):
        raise Error(
            "Expected positive repetitions and 0, 1, 4, 8 or 16 workers"
        )
    with DeviceContext() as ctx:
        var host = List[AlignmentBatch]()
        var device = List[DeviceBamBatch]()
        var source = BamReader(path, workers=8).batches()
        while case .some(var batch) = source.next_batch():
            host.append(batch^)
        var stream = BamReader(path, workers=8).device_batches(ctx)
        while case .some(var batch) = stream.next_batch():
            device.append(batch^)
        ctx.synchronize()
        print("task,path,workers,trial,records,ns")
        comptime for task in range(5):
            measure[task](ctx, path, trials, host, device, only)
