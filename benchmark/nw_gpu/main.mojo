"""Compare packed GPU and multicore CPU global alignment, scoring only."""

from std.sys import argv, num_physical_cores
from std.time import perf_counter_ns
from max.algorithm import parallelize
from max.gpu.host import DeviceContext
from blazeseq import FastqBatch, FastqReader
from benchmark.fastq_batches import CPU_ROWS, sequences
from benchmark.nw_gpu.execution import run_gpu, Scores


# Stable mode IDs consumed by report.py.
comptime CPU_PARALLEL = 0
comptime GPU_WALL = 1
comptime GPU_PROFILE = 2
comptime NUM_MODES = GPU_PROFILE + 1


def cpu_score(reference: Span[Byte, _], query: Span[Byte, _]) -> Int32:
    """Fixed reference length as in the GPU fast path, with raw query bytes."""
    var row = Array[Int32, 41](fill=0)
    comptime for i in range(41):
        row[i] = -Int32(i)
    for j in range(len(query)):
        var left = -Int32(j + 1)
        var diag = -Int32(j)
        comptime for i in range(1, 41):
            var above = row[i]
            var delta = Int32(1) if reference[i - 1] == query[j] else Int32(-1)
            left = max(diag + delta, max(above, left) - 1)
            row[i] = left
            diag = above
    return row[40]


def cpu[
    save: Bool
](
    path: String, reference: String, workers: Int, mut expected: List[Int32]
) raises -> Scores:
    var reader = FastqReader(path)
    var s = Scores(0, 0, 0, 0)
    var batch = FastqBatch()
    var scores = List[Int32](length=CPU_ROWS, fill=0)
    while reader.read_into(batch, max_records=CPU_ROWS):
        var n = len(batch)
        var reads = sequences(batch)
        var output = scores.unsafe_ptr()

        # Each worker writes only its ordered, disjoint range.
        def work(
            t: Int,
        ) {imm output, imm n, imm workers, imm reads, imm reference}:
            for i in range(t * n // workers, (t + 1) * n // workers):
                output[unsafe_offset=i] = cpu_score(
                    reference.as_bytes(), reads[i]
                )

        var start = Int(perf_counter_ns())
        parallelize(work, workers, workers)
        s.compute_ns += Int(perf_counter_ns()) - start
        for i in range(n):
            s.checksum += Int(scores[i])
        comptime if save:
            expected.extend(Span(scores)[:n])
        s.bases += batch.seq_len()
        s.reads += n
    return s^


def gpu[
    verify: Bool, profile: Bool
](
    ctx: DeviceContext,
    path: String,
    reference: String,
    expected: Span[Int32, _],
) raises -> Scores:
    var reader = FastqReader(path)
    return run_gpu[verify, profile](ctx, reader, reference, expected)


def main() raises:
    var args = argv()
    if len(args) != 2:
        raise Error("Expected one FASTQ path")
    var path = String(args[1])
    var reference = String("ACGT") * 10
    var workers = num_physical_cores()
    var expected = List[Int32]()
    with DeviceContext() as ctx:
        var baseline = cpu[True](path, reference, workers, expected)
        _ = gpu[True, False](ctx, path, reference, Span(expected))
        print("trial mode workers reads bases checksum wall_ns compute_ns")
        for trial in range(1, 6):
            for i in range(NUM_MODES):
                var mode = (trial + i) % NUM_MODES
                var start = Int(perf_counter_ns())
                var s: Scores
                if mode == CPU_PARALLEL:
                    s = cpu[False](path, reference, workers, expected)
                elif mode == GPU_WALL:
                    s = gpu[False, False](ctx, path, reference, Span(expected))
                else:
                    s = gpu[False, True](ctx, path, reference, Span(expected))
                var elapsed = Int(perf_counter_ns()) - start
                if (
                    s.reads != baseline.reads
                    or s.bases != baseline.bases
                    or s.checksum != baseline.checksum
                ):
                    raise Error("Inconsistent alignment run")
                print(
                    trial,
                    mode,
                    workers,
                    s.reads,
                    s.bases,
                    s.checksum,
                    elapsed,
                    s.compute_ns,
                )
