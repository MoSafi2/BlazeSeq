"""Host-to-device costs including submission, optional staging and completion."""
from max.gpu.host import DeviceContext
from std.time import perf_counter_ns


def measure(ctx: DeviceContext, n: Int, pieces: Int) raises:
    var src = List[Byte](length=n, fill=0)
    for i in range(n):
        src[i] = Byte(i * 17 + (i >> 12) + (i >> 20) * 11)
    var pinned = ctx.enqueue_create_host_buffer[.uint8](n)
    var back = ctx.enqueue_create_host_buffer[.uint8](n)
    var dst = ctx.enqueue_create_buffer[.uint8](n)
    pinned.as_span().copy_from(src[:])
    ctx.synchronize()
    var width = n // pieces
    var loops = max(4, min(4096, (128 * 1024 * 1024) // n))
    for mode in ["pageable", "pinned", "stage", "sync"]:
        for run in range(4):
            dst.enqueue_fill(0)
            ctx.synchronize()
            var start = perf_counter_ns()
            for _ in range(loops if run else 1):
                if mode == "stage":
                    # The prior DMA must finish before this single slot can be reused.
                    ctx.synchronize()
                    pinned.as_span().copy_from(src[:])
                for i in range(pieces):
                    var part = dst.create_sub_buffer[.uint8](i * width, width)
                    if mode == "pageable":
                        ctx.enqueue_copy(
                            part, src.unsafe_ptr().unsafe_offset(i * width)
                        )
                    else:
                        ctx.enqueue_copy(
                            part,
                            pinned.create_sub_buffer[.uint8](i * width, width),
                        )
                if mode == "sync":
                    ctx.synchronize()
            ctx.synchronize()
            var elapsed = perf_counter_ns() - start
            ctx.enqueue_copy(back, dst)
            ctx.synchronize()
            if back.as_span() != src[:]:
                raise Error("H2D verification failed")
            if run:
                print(n, pieces, mode, run, loops, elapsed, sep=",")


def main() raises:
    with DeviceContext() as ctx:
        print("bytes,pieces,mode,trial,loops,ns")
        for size in [4096, 65536, 262144, 1048576, 4194304, 16777216, 67108864]:
            measure(ctx, size, 1)
            if size == 1048576 or size == 16777216:
                measure(ctx, size, 8)
