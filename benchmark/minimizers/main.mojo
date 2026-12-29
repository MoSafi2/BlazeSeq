"""Repeatable wall-clock runs, separate synchronized profiles and verification."""

from std.sys import argv, num_physical_cores
from std.time import perf_counter_ns
from max.algorithm import parallelize
from max.gpu.host import DeviceContext
from blazeseq import FastqBatch, FastqReader
from benchmark.fastq_batches import CPU_ROWS, sequences
from benchmark.minimizers.cpu import Sketch
from benchmark.minimizers.execution import Stats, run_gpu


# Stable mode IDs consumed by report.py.
comptime CPU_SERIAL = 0
comptime CPU_PARALLEL = 1
comptime GPU_COUNT_WRITE = 2
comptime GPU_STAGE_GATHER = 3
comptime NUM_MODES = GPU_STAGE_GATHER + 1


def cpu[
    parallel: Bool, verify: Bool
](path: String, workers: Int) raises -> Stats:
    var reader = FastqReader(path)
    var stats = Stats()
    var expected = Sketch()
    var shards = List[Sketch]()
    for _ in range(workers):
        shards.append(Sketch())
    var batch = FastqBatch()
    while reader.read_into(batch, max_records=CPU_ROWS):
        var n = len(batch)
        var reads = sequences(batch)
        var start = Int(perf_counter_ns())
        # Fixed, non-overlapping shards. Their concatenation is in read order.
        var outputs = shards.unsafe_ptr()

        def work(t: Int) {imm outputs, imm n, imm workers, imm reads}:
            ref output = outputs[unsafe_offset=t]
            output.clear()
            for i in range(t * n // workers, (t + 1) * n // workers):
                output.extract(reads[i])

        comptime if parallel:
            parallelize(work, workers, workers)
        else:
            work(0)
        stats.compute += Int(perf_counter_ns()) - start
        for t in range(workers):
            ref result = shards[t]
            stats.entries += len(result.hashes)
            comptime if verify:
                expected.clear()
                for i in range(t * n // workers, (t + 1) * n // workers):
                    expected.extract(reads[i])
                if (
                    result.hashes != expected.hashes
                    or result.positions != expected.positions
                    or result.ends != expected.ends
                ):
                    raise Error(
                        "CPU mismatch at batch starting with read ", stats.reads
                    )
        stats.bases += batch.seq_len()
        stats.reads += n
    return stats^


def gpu[
    stage: Bool, profile: Bool, verify: Bool
](ctx: DeviceContext, path: String) raises -> Stats:
    var reader = FastqReader(path)
    comptime if verify:
        var check = FastqReader(path)
        return run_gpu[stage, True, profile](ctx, reader, check^)
    else:
        return run_gpu[stage, False, profile](ctx, reader, None)


def run[
    profile: Bool, verify: Bool
](ctx: DeviceContext, path: String, mode: Int, workers: Int, trial: Int) raises:
    var begin = Int(perf_counter_ns())
    var s: Stats
    if mode == CPU_SERIAL:
        s = cpu[False, verify](path, 1)
    elif mode == CPU_PARALLEL:
        s = cpu[True, verify](path, workers)
    elif mode == GPU_COUNT_WRITE:
        s = gpu[False, profile, verify](ctx, path)
    else:
        s = gpu[True, profile, verify](ctx, path)
    var elapsed = Int(perf_counter_ns()) - begin
    print(
        trial,
        mode,
        workers,
        s.reads,
        s.bases,
        s.entries,
        elapsed,
        s.compute,
        s.first,
        s.prefix,
        s.finish,
        s.download,
        s.peak,
        s.scratch,
        s.staging,
    )


def main() raises:
    var args = argv()
    if len(args) < 2:
        raise Error("Expected FASTQ path")
    var path = String(args[1])
    var workers = num_physical_cores()
    with DeviceContext() as ctx:
        if len(args) == 3 and args[2] == "profile":
            for i in range(GPU_COUNT_WRITE, NUM_MODES):
                run[True, False](ctx, path, i, workers, -2)
            return
        # Check each strategy, warm up, then rotate the timed order.
        for i in range(NUM_MODES):
            run[False, True](ctx, path, i, workers, -1)
        for i in range(NUM_MODES):
            run[False, False](ctx, path, i, workers, 0)
        for trial in range(1, 6):
            for i in range(NUM_MODES):
                run[False, False](
                    ctx, path, (i + trial) % NUM_MODES, workers, trial
                )
            # Negative trial IDs separate synchronized stage profiles.
            for i in range(NUM_MODES):
                run[True, False](
                    ctx, path, (i + trial) % NUM_MODES, workers, -trial - 1
                )
