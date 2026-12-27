"""BAM file to native device records, with a separate round-trip check."""
from blazeseq import BamReader, DeviceBamBatch, StagedBamBatch
from max.gpu.host import DeviceContext
from std.sys import argv
from std.time import perf_counter_ns


def measure(
    ctx: DeviceContext,
    path: String,
    workers: Int,
    mode: Int,
    budget: Int,
    trial: Int,
) raises -> Tuple[Int, Int]:
    var rows = 0
    var size = 0
    var batches = 0
    var start = perf_counter_ns()
    var reader = BamReader(path, workers=workers)
    if mode < 2:
        var src = reader^.batches(max_records=65536)
        while case .some(var batch) = src.next_batch():
            if mode == 1:
                var host = StagedBamBatch(batch, ctx)
                var device = host.to_device(ctx)
                rows += device.num_records
                size += device.num_bytes
            else:
                rows += len(batch)
                size += batch.encoded_size()
            batches += 1
    else:
        var src = reader^.device_batches(ctx, pinned_bytes=budget)
        var pending = src.next_batch()
        if pending:
            var dst = pending.take()
            while True:
                rows += dst.num_records
                size += dst.num_bytes
                batches += 1
                if mode == 2:
                    ctx.synchronize()
                if mode == 3:
                    pending = src.next_batch()
                    if not pending:
                        break
                    dst = pending.take()
                elif not src.read_into(dst):
                    break
    ctx.synchronize()
    var wall = perf_counter_ns() - start
    if trial:
        print(
            workers,
            mode,
            budget if mode >= 2 else 0,
            trial,
            rows,
            size,
            batches,
            wall,
            sep=",",
        )
    return rows, size


def verify(ctx: DeviceContext, path: String, workers: Int, budget: Int) raises:
    var reference = BamReader(path)
    var src = BamReader(path, workers=workers).device_batches(
        ctx, pinned_bytes=budget
    )
    var pending = src.next_batch()
    if pending:
        var dst = pending.take()
        while True:
            var host = dst.copy_to_host(ctx)
            var view = host.view()
            for i in range(len(view)):
                var row = reference.next_view()
                if not row or view.encoded_record(i)[4:] != row.value()._data:
                    raise Error("Device BAM differs from reference")
            if not src.read_into(dst):
                break
    if reference.next_view():
        raise Error("Missing device records")


def main() raises:
    var a = argv()
    var path = String(a[1])
    var trials = Int(String(a[2]))
    var budget = Int(String(a[3])) * 1024
    var only = Int(String(a[4]))
    if trials < 1:
        raise Error("Expected positive repetitions")
    with DeviceContext() as ctx:
        print("workers,mode,pinned_bytes,trial,records,bytes,batches,wall_ns")
        var count = -1
        var size = -1
        for workers in [1, 4, 8, 16]:
            if only and workers != only:
                continue
            verify(ctx, path, workers, budget)
            for trial in range(trials + 1):
                for i in range(5):
                    var mode = (trial + i) % 5
                    var n, total = measure(
                        ctx, path, workers, mode, budget, trial
                    )
                    if count == -1:
                        count = n
                        size = total
                    if n != count or total != size:
                        raise Error("BAM record count or size mismatch")
