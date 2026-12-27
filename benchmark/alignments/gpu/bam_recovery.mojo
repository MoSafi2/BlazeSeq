"""Paired whole-window and local recovery using identical GPU anchors."""
from std.sys import argv
from std.time import perf_counter_ns
from max.gpu.host import DeviceContext
from bam_framing import Stats, framed


def same(a: Stats, b: Stats) raises:
    if (
        a.rows != b.rows
        or a.size != b.size
        or a.carries != b.carries
        or a.retries != b.retries
        or a.batches != b.batches
    ):
        raise Error("Recovery paths disagree")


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
        var expected = framed[True, local=True](ctx, path, w, cap)
        same(expected, framed[True](ctx, path, w, cap))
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
            for j in range(2):
                var local = (j + trial) % 2 == 1
                var start = perf_counter_ns()
                var actual: Stats
                if local:
                    actual = framed[False, local=True](ctx, path, w, cap)
                else:
                    actual = framed[False](ctx, path, w, cap)
                var elapsed = perf_counter_ns() - start
                same(expected, actual)
                if trial:
                    print(
                        w,
                        "local" if local else "whole",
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
