"""Compare verified tile guesses with deterministic length traversal."""
from std.sys import argv
from std.time import perf_counter_ns
from max.gpu.host import DeviceContext
from bam_framing import Stats, current, framed


def main() raises:
    var args = argv()
    if len(args) != 5:
        raise Error("Expected input.bam trials window_KiB workers")
    var path = String(args[1])
    var trials = Int(String(args[2]))
    var kib = Int(String(args[3]))
    var w = Int(String(args[4]))
    if trials < 0 or kib < 64 or kib > 65536 or w < 1 or w > 64:
        raise Error("Invalid benchmark parameters")
    var cap = kib * 1024
    with DeviceContext() as ctx:
        print(
            "workers,mode,window_kib,trial,records,bytes,batches,carries,retries,ns"
        )
        var expected = framed[True, 4](ctx, path, w, cap)
        comptime for k in range(2):
            var check = framed[True, 3 + k * 2](ctx, path, w, cap)
            if check.rows != expected.rows or check.size != expected.size:
                raise Error("Incorrect verified output")
        if not trials:
            print(
                w,
                "check",
                kib,
                0,
                expected.rows,
                expected.size,
                expected.batches,
                expected.carries,
                expected.retries,
                0,
                sep=",",
            )
            return
        for trial in range(trials + 1):
            for j in range(5):
                var mode = (j + trial) % 5
                var start = perf_counter_ns()
                var actual: Stats
                if mode == 0:
                    actual = current(ctx, path, w, cap, True)
                elif mode == 1:
                    actual = framed[False](ctx, path, w, cap)
                elif mode == 2:
                    actual = framed[False, 3](ctx, path, w, cap)
                elif mode == 3:
                    actual = framed[False, 4](ctx, path, w, cap)
                else:
                    actual = framed[False, 5](ctx, path, w, cap)
                var elapsed = perf_counter_ns() - start
                if actual.rows != expected.rows or actual.size != expected.size:
                    raise Error("Incorrect output totals")
                if trial:
                    print(
                        w,
                        ["public", "tile", "serial_gpu", "every32", "every1"][
                            mode
                        ],
                        kib,
                        trial,
                        actual.rows,
                        actual.size,
                        actual.batches,
                        actual.carries,
                        actual.retries,
                        elapsed,
                        sep=",",
                    )
