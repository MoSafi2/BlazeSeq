"""Time file-to-array and resident aggregation separately."""
from std.sys import argv
from std.sys.info import num_logical_cores
from std.time import perf_counter_ns
from max.gpu.host import DeviceContext
from blazeseq import AlignmentBatch, BamReader, DeviceBamBatch
from examples.bam_gpu_pileup.aggregate import (
    Region,
    cpu,
    gpu,
    cpu_row,
    cpu_group,
    finish,
    launch,
)


def measure[
    full: Bool
](ctx: DeviceContext, path: String, r: Region, trials: Int) raises:
    var expected = cpu[full](path, r, 1)
    finish[full](expected, r)
    var host = List[AlignmentBatch]()
    var device = List[DeviceBamBatch]()
    var src = BamReader(path).batches(max_records=1024)
    while case .some(var batch) = src.next_batch():
        host.append(batch^)
    if not len(host):
        raise Error("Empty BAM")
    var stream = BamReader(path).device_batches(ctx)
    while case .some(var batch) = stream.next_batch():
        device.append(batch^)
    var dst = ctx.enqueue_create_buffer[.int64](len(expected))
    ctx.synchronize()
    var limit = min(64, max(1, num_logical_cores()))
    var workers = 1
    var mode = "pileup" if full else "coverage"
    while True:
        for trial in range(trials + 1):
            # Resident data uses no BGZF workers. Run each GPU layout once per trial.
            if workers == 1:
                comptime for layout in range(2):
                    comptime lanes = 1 << (5 * layout)
                    comptime if full or lanes == 1:
                        dst.enqueue_fill(0)
                        ctx.synchronize()
                        var begin = perf_counter_ns()
                        for i in range(len(device)):
                            launch[full, lanes](ctx, device[i], r, dst)
                        ctx.synchronize()
                        var elapsed = perf_counter_ns() - begin
                        var result = List[Int64](length=len(expected), fill=0)
                        ctx.enqueue_copy(result, dst)
                        ctx.synchronize()
                        finish[full](result, r)
                        if result != expected:
                            raise Error("Resident GPU mismatch")
                        if trial:
                            print(
                                mode,
                                "resident_gpu",
                                0,
                                lanes,
                                trial,
                                elapsed,
                                sep=",",
                            )
            var counts = List[Int64](length=len(expected), fill=0)
            var ptr = counts.unsafe_ptr().unsafe_origin_cast[
                MutUntrackedOrigin
            ]()
            var start = perf_counter_ns()
            if workers == 1:
                for i in range(len(host)):
                    for row in host[i]:
                        cpu_row[full, False](row, r, ptr)
            else:
                cpu_group[full](host, r, ptr, workers)
            var ns = perf_counter_ns() - start
            finish[full](counts, r)
            if counts != expected:
                raise Error("Resident CPU mismatch")
            if trial:
                print(mode, "resident_cpu", workers, 0, trial, ns, sep=",")
            var variants = 3 if full else 2
            for k in range(variants):
                var variant = (trial + k) % variants
                var actual: List[Int64]
                start = perf_counter_ns()
                if variant == 0:
                    actual = cpu[full](path, r, workers)
                elif variant == 1:
                    actual = gpu[full, 1](ctx, path, r, workers)
                else:
                    comptime if full:
                        actual = gpu[True, 32](ctx, path, r, workers)
                    else:
                        raise Error("Unexpected coverage variant")
                finish[full](actual, r)
                ns = perf_counter_ns() - start
                if actual != expected:
                    raise Error("File mismatch")
                if trial:
                    print(
                        mode,
                        "cpu" if variant == 0 else "gpu",
                        workers,
                        [0, 1, 32][variant],
                        trial,
                        ns,
                        sep=",",
                    )
        if workers == limit:
            break
        workers = min(workers * 2, limit)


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
    print("mode,path,workers,lanes,trial,ns")
    with DeviceContext() as ctx:
        measure[False](ctx, path, r, trials)
        measure[True](ctx, path, r, trials)
