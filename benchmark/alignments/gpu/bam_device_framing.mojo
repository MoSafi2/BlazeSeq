"""Paired public BAM device reader benchmark."""
from std.sys import argv
from std.sys.info import num_logical_cores
from std.time import perf_counter_ns
from max.gpu.host import DeviceContext
from blazeseq import BamReader


def run[
    verify: Bool
](ctx: DeviceContext, path: String, workers: Int, gpu: Bool) raises -> Tuple[
    Int, Int, Int
]:
    var stream = BamReader(path, workers=workers).device_batches(
        ctx, gpu_framing=gpu
    )
    var rows = 0
    var size = 0
    var batches = 0
    var reader: Optional[type_of(BamReader(path))] = None
    comptime if verify:
        reader = BamReader(path)
    var pending = stream.next_batch()
    if pending:
        var dst = pending.take()
        while True:
            rows += dst.num_records
            size += dst.num_bytes
            batches += 1
            if dst.num_records <= 0 or dst.num_records > 65536:
                raise Error("Invalid batch size")
            comptime if verify:
                var host = dst.copy_to_host(ctx)
                var view = host.view()
                for j in range(len(view)):
                    var row = reader.value().next_view()
                    if (
                        not row
                        or view.encoded_record(j)[4:] != row.value()._data
                    ):
                        raise Error("Device record mismatch")
            if not stream.read_into(dst):
                break
    ctx.synchronize()
    comptime if verify:
        if reader.value().next_view():
            raise Error("Missing records")
    return (rows, size, batches)


def main() raises:
    var args = argv()
    if len(args) != 3:
        raise Error("Expected input.bam trials")
    var path = String(args[1])
    var trials = Int(String(args[2]))
    if trials < 0:
        raise Error("Negative trial count")
    with DeviceContext() as ctx:
        print("workers,framing,trial,records,bytes,batches,ns")
        var workers = 1
        var limit = min(64, max(1, num_logical_cores()))
        while True:
            var expected = run[True](ctx, path, workers, True)
            if trials == 0:
                return
            for t in range(trials + 1):
                for i in range(2):
                    var gpu = (t + i) % 2 == 1
                    var start = perf_counter_ns()
                    var actual = run[False](ctx, path, workers, gpu)
                    var elapsed = perf_counter_ns() - start
                    if actual[0] != expected[0] or actual[1] != expected[1]:
                        raise Error("Record or byte count mismatch")
                    if t:
                        print(
                            workers,
                            "gpu" if gpu else "cpu",
                            t,
                            actual[0],
                            actual[1],
                            actual[2],
                            elapsed,
                            sep=",",
                        )
            if workers == limit:
                break
            workers = min(limit, workers * 2)
