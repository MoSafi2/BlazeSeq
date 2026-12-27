"""Paired CPU, fixed tile GPU and two BGZF-guided GPU comparisons."""
from std.sys import argv
from std.time import perf_counter_ns
from max.gpu.host import DeviceContext
from bam_framing import Stats, current, framed


def same(a: Stats, b: Stats) raises:
    if a.rows != b.rows or a.size != b.size:
        raise Error("Different output totals")


def main() raises:
    var args = argv()
    if len(args) != 5:
        raise Error("Expected input.bam trials window_KiB workers")
    var path = String(args[1])
    var trials = Int(String(args[2]))
    var kib = Int(String(args[3]))
    var w = Int(String(args[4]))
    if trials < -1 or kib < 64 or kib > 65536 or w < 1 or w > 64:
        raise Error("Invalid benchmark parameters")
    var cap = kib * 1024
    with DeviceContext() as ctx:
        if trials == -1:
            print("mode,bytes,records,searches,starts,retries,ns")
            var reference = framed[False, 0, True](ctx, path, w, cap)
            same(reference, framed[False, 1, True](ctx, path, w, cap))
            same(reference, framed[False, 2, True](ctx, path, w, cap))
            return
        print(
            "workers,mode,window_kib,trial,records,bytes,batches,carries,retries,ns"
        )
        var expected = framed[True](ctx, path, w, cap)
        same(expected, framed[True, 1](ctx, path, w, cap))
        same(expected, framed[True, 2](ctx, path, w, cap))
        if not trials:
            return
        for trial in range(trials + 1):
            for j in range(4):
                var mode = (j + trial) % 4
                var start = perf_counter_ns()
                var result: Stats
                if mode == 0:
                    result = current(ctx, path, w, cap, True)
                elif mode == 1:
                    result = framed[False](ctx, path, w, cap)
                elif mode == 2:
                    result = framed[False, 1](ctx, path, w, cap)
                else:
                    result = framed[False, 2](ctx, path, w, cap)
                var ns = perf_counter_ns() - start
                same(expected, result)
                if trial:
                    print(
                        w,
                        ["public", "tile", "member", "dense"][mode],
                        kib,
                        trial,
                        result.rows,
                        result.size,
                        result.batches,
                        result.carries,
                        result.retries,
                        ns,
                        sep=",",
                    )
