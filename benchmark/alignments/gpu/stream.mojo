"""Cached byte stream throughput before record framing or device computation."""
from std.pathlib import Path
from std.sys import argv
from std.time import perf_counter_ns
from blazeseq.io import Reader, FileReader, BgzfReader, read_into_span
from max.gpu.host import DeviceContext, HostBuffer, DeviceBuffer, DeviceEvent


def drain(
    ctx: DeviceContext,
    mut reader: Some[Reader],
    mut slots: List[HostBuffer[DType.uint8]],
    mut events: List[DeviceEvent],
    dst: DeviceBuffer[DType.uint8],
    back: HostBuffer[DType.uint8],
    chunk: Int,
    depth: Int,
    verify: Bool,
) raises -> Int:
    var total = 0
    var i = 0
    while True:
        var s = i % max(depth, 1)
        if depth and i >= depth:
            events[s].synchronize()
        ref host = slots[s]
        var n = 0
        while n < chunk:
            var got = Int(read_into_span(reader, host.as_span(), chunk - n, n))
            if not got:
                break
            n += got
        if not n:
            break
        if depth:
            var part = dst.create_sub_buffer[.uint8](0, n)
            ctx.enqueue_copy(part, host.create_sub_buffer[.uint8](0, n))
            ctx.stream().record_event(events[s])
            if verify:
                ctx.enqueue_copy(back.create_sub_buffer[.uint8](0, n), part)
                ctx.synchronize()
                if back.as_span()[:n] != host.as_span()[:n]:
                    raise Error("Stream mismatch")
        total += n
        i += 1
    ctx.synchronize()
    return total


def run[
    decode: Bool
](
    ctx: DeviceContext, path: String, workers: Int, chunk: Int, trials: Int
) raises:
    var slots = List[HostBuffer[DType.uint8]]()
    var events = List[DeviceEvent]()
    for _ in range(2):
        slots.append(ctx.enqueue_create_host_buffer[.uint8](chunk))
        events.append(ctx.create_event())
    var dst = ctx.enqueue_create_buffer[.uint8](chunk)
    var back = ctx.enqueue_create_host_buffer[.uint8](chunk)
    ctx.synchronize()
    var expected = 0
    for trial in range(trials + 1):
        for depth in range(3):
            var start = perf_counter_ns()
            var total: Int
            try:
                comptime if decode:
                    var reader = BgzfReader(
                        FileReader(Path(path)), workers=workers
                    )
                    total = drain(
                        ctx,
                        reader,
                        slots,
                        events,
                        dst,
                        back,
                        chunk,
                        depth,
                        trial == 0,
                    )
                else:
                    var reader = FileReader(Path(path))
                    total = drain(
                        ctx,
                        reader,
                        slots,
                        events,
                        dst,
                        back,
                        chunk,
                        depth,
                        trial == 0,
                    )
            except e:
                ctx.synchronize()
                raise e^
            var ns = perf_counter_ns() - start
            if not expected:
                expected = total
            if not total or total != expected:
                raise Error("Unexpected stream length")
            if trial:
                print(
                    "decoded" if decode else "compressed",
                    workers if decode else 0,
                    chunk,
                    depth,
                    trial,
                    total,
                    ns,
                    sep=",",
                )


def main() raises:
    var args = argv()
    if len(args) != 4:
        raise Error("path workers trials")
    var w = Int(String(args[2]))
    var trials = Int(String(args[3]))
    if w < 1 or trials < 1:
        raise Error("Invalid workers or trials")
    with DeviceContext() as ctx:
        print("input,workers,chunk,slots,trial,bytes,ns")
        for chunk in [65536, 1048576, 16777216]:
            run[False](ctx, String(args[1]), w, chunk, trials)
            run[True](ctx, String(args[1]), w, chunk, trials)
