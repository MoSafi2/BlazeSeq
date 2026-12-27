"""Repeatable wall-clock runs, separate synchronized profiles and verification."""

from std.sys import argv, num_physical_cores
from std.time import perf_counter_ns
from max.algorithm import parallelize
from max.gpu.host import DeviceContext
from blazeseq import FastqReader
from examples.minimizers_gpu.cpu import Sketch
from examples.minimizers_gpu.execution import Stats, run_gpu, RECORDS


def cpu[
    parallel: Bool, profile: Bool, verify: Bool
](path: String, workers: Int) raises -> Stats:
    var reader = FastqReader(path)
    var stats = Stats()
    var expected = Sketch()
    comptime if not parallel and not profile:
        while case .some(record) = reader.next_view():
            var seq = record.sequence().as_bytes()
            expected.clear()
            expected.extract(seq)
            stats.bases += len(seq)
            stats.entries += len(expected.hashes)
            stats.reads += 1
        return stats^
    var shards = List[Sketch]()
    for _ in range(workers):
        shards.append(Sketch())
    var bases = List[Byte]()
    var ends = List[Int]()
    while True:
        bases.clear()
        ends.clear()
        while len(bases) < 8 * 1024 * 1024 and len(ends) < RECORDS:
            var record = reader.next_view()
            if not record:
                break
            bases.extend(record.value().sequence().as_bytes())
            ends.append(len(bases))
        var n = len(ends)
        if not n:
            break
        var start = Int(perf_counter_ns())
        # Fixed, non-overlapping shards. Their concatenation is in read order.
        var outputs = shards.unsafe_ptr()

        def work(t: Int) {imm outputs, imm n, imm workers, imm bases, imm ends}:
            ref output = outputs[unsafe_offset=t]
            output.clear()
            for i in range(t * n // workers, (t + 1) * n // workers):
                var lo = ends[i - 1] if i else 0
                output.extract(Span(bases)[lo : ends[i]])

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
                    var lo = ends[i - 1] if i else 0
                    expected.extract(Span(bases)[lo : ends[i]])
                if (
                    result.hashes != expected.hashes
                    or result.positions != expected.positions
                    or result.ends != expected.ends
                ):
                    raise Error(
                        "CPU mismatch at batch starting with read ", stats.reads
                    )
        stats.bases += len(bases)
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
    if mode == 0:
        s = cpu[False, profile, verify](path, 1)
    elif mode == 1:
        s = cpu[True, profile, verify](path, workers)
    elif mode == 2:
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
            for i in range(2, 4):
                run[True, False](ctx, path, i, workers, -2)
            return
        for i in range(4):
            run[False, True](ctx, path, i, workers, -1)
        for i in range(4):
            run[False, False](ctx, path, i, workers, 0)
        for trial in range(1, 6):
            for i in range(4):
                run[False, False](ctx, path, (i + trial) % 4, workers, trial)
            for i in range(4):
                run[True, False](
                    ctx, path, (i + trial) % 4, workers, -trial - 1
                )
