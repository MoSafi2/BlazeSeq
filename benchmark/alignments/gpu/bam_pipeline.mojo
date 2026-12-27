"""End-to-end GPU aggregation with both runtime framing modes."""
from std.sys import argv
from std.sys.info import num_logical_cores
from std.time import perf_counter_ns
from max.gpu.host import DeviceContext
from blazeseq import BamReader
from examples.bam_gpu_pileup.aggregate import Region, cpu, gpu, finish


def measure[
    full: Bool
](ctx: DeviceContext, path: String, r: Region, trials: Int) raises:
    var expected = cpu[full](path, r, 1)
    finish[full](expected, r)
    var limit = min(64, max(1, num_logical_cores()))
    var workers = 1
    while True:
        for t in range(trials + 1):
            for i in range(2):
                var framing = (t + i) % 2 == 1
                var start = perf_counter_ns()
                var actual = gpu[full, 32 if full else 1](
                    ctx, path, r, workers, framing
                )
                finish[full](actual, r)
                var elapsed = perf_counter_ns() - start
                if actual != expected:
                    raise Error("Counter mismatch")
                if t:
                    print(
                        "pileup" if full else "coverage",
                        "gpu" if framing else "cpu",
                        workers,
                        t,
                        elapsed,
                        sep=",",
                    )
        if workers == limit:
            break
        workers = min(limit, workers * 2)


def main() raises:
    var args = argv()
    if len(args) != 6:
        raise Error("Expected path.bam reference start end trials")
    var path = String(args[1])
    var src = BamReader(path)
    guard case .some(tid) = src.header().reference_id(String(args[2])) else:
        raise Error("Unknown reference")
    var first = Int(String(args[3])) - 1
    var end = Int(String(args[4]))
    var trials = Int(String(args[5]))
    if (
        trials < 1
        or first < 0
        or first >= end
        or end > src.header().reference(tid).value().length
    ):
        raise Error("Invalid region or trial count")
    var r = Region(tid, first, end - first, 0, 0)
    print("mode,framing,workers,trial,ns")
    with DeviceContext() as ctx:
        measure[False](ctx, path, r, trials)
        measure[True](ctx, path, r, trials)
