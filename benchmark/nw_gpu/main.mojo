"""Compare packed GPU and multicore CPU global alignment, scoring only."""

from std.sys import argv, num_physical_cores
from std.time import perf_counter_ns
from max.algorithm import parallelize
from max.gpu.host import DeviceContext
from blazeseq import FastqReader
from benchmark.nw_gpu.execution import run_gpu, Scores, RECORDS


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
    var bases = List[Byte]()
    var ends = List[Int]()
    var scores = List[Int32](length=RECORDS, fill=0)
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
        var output = scores.unsafe_ptr()

        # Each worker writes only its ordered, disjoint range.
        def work(
            t: Int,
        ) {imm output, imm n, imm workers, imm bases, imm ends, imm reference}:
            for i in range(t * n // workers, (t + 1) * n // workers):
                var lo = ends[i - 1] if i else 0
                output[unsafe_offset=i] = cpu_score(
                    reference.as_bytes(), Span(bases)[lo : ends[i]]
                )

        var start = Int(perf_counter_ns())
        parallelize(work, workers, workers)
        s.compute_ns += Int(perf_counter_ns()) - start
        for i in range(n):
            s.checksum += Int(scores[i])
        comptime if save:
            expected.extend(Span(scores)[:n])
        s.bases += len(bases)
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
    var check = Optional[type_of(reader)]()
    return run_gpu[verify, profile](ctx, reader, reference, check, expected)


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
            for i in range(3):
                var mode = (trial + i) % 3
                var start = Int(perf_counter_ns())
                var s: Scores
                if mode == 0:
                    s = cpu[False](path, reference, workers, expected)
                elif mode == 1:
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
