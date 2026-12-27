"""Exact length chains for the benchmark, without candidate discovery."""
from std.atomic import Atomic
from max.gpu import global_idx
from max.gpu.host import DeviceContext, HostBuffer
from blazeseq import DeviceBamBatch
from blazeseq.CONSTS import MAX_CAPACITY
from blazeseq.bam._framing import Data, In, Out, Scratch, advance


def serial(data: Data, size: Int64, offsets: Out, info: Out):
    var p = 0
    var rows = 0
    info[unsafe_offset=2] = 0
    while p < Int(size):
        var end = advance[False](data, p, Int(size), 0)
        if end < 0:
            info[unsafe_offset=0] = -1
            return
        if not end:
            break
        offsets[unsafe_offset=rows] = Int64(p)
        rows += 1
        p = end
    offsets[unsafe_offset=rows] = Int64(p)
    info[unsafe_offset=0] = Int64(rows)
    info[unsafe_offset=1] = Int64(p)


def expand[
    stride: Int
](data: Data, size: Int64, starts: In, rows: Int64, offsets: Out, info: Out):
    var i = global_idx.x
    var first = i * stride
    if i == 0:
        offsets[unsafe_offset=Int(rows)] = size
    if first >= Int(rows):
        return
    var stop = min(first + stride, Int(rows))
    var p = Int(starts[unsafe_offset=i])
    var limit = Int(starts[unsafe_offset=i + 1]) if stop < Int(rows) else Int(
        size
    )
    for j in range(first, stop):
        var end = advance[False](data, p, limit, 0)
        if end <= 0:
            _ = Atomic.fetch_add[ordering=.relaxed](info, -(Int64(1) << 32))
            return
        offsets[unsafe_offset=j] = Int64(p)
        p = end
    if p != limit:
        _ = Atomic.fetch_add[ordering=.relaxed](info, -(Int64(1) << 32))


def checkpoints[
    stride: Int
](
    ctx: DeviceContext,
    scratch: Scratch,
    batch: DeviceBamBatch,
    src: Span[Byte, _],
    carry: Int,
    mut prefix: Int,
    positions: HostBuffer[.int64],
) raises:
    var n = carry + len(src)
    var rows = 0
    var p = 0
    # Keep only the first four bytes of a partial record on the CPU.
    # The full suffix is retained on device by the common window loop.
    if carry:
        for i in range(carry, min(4, n)):
            prefix |= Int(src[i - carry]) << (8 * i)
        if n >= 4:
            if prefix < 32 or prefix > MAX_CAPACITY:
                raise Error("Invalid BAM layout")
            if prefix + 4 <= n:
                positions[0] = 0
                rows = 1
                p = prefix + 4
    if p or not carry:
        while p + 4 <= n:
            var i = p - carry
            var length = 0
            comptime for j in range(4):
                length |= Int(src[i + j]) << (8 * j)
            if length < 32 or length > MAX_CAPACITY:
                raise Error("Invalid BAM layout")
            if p + 4 + length > n:
                break
            if rows % stride == 0:
                positions[rows // stride] = Int64(p)
            rows += 1
            p += 4 + length
        prefix = 0
        for i in range(min(4, n - p)):
            prefix |= Int(src[p - carry + i]) << (8 * i)
    var count = (rows + stride - 1) // stride
    if count:
        ctx.enqueue_copy(
            scratch.starts.create_sub_buffer[.int64](0, count),
            positions.create_sub_buffer[.int64](0, count),
        )
    scratch.host[0] = Int64(rows)
    scratch.host[1] = Int64(p)
    scratch.host[2] = 0
    ctx.enqueue_copy(scratch.info, scratch.host)
    ctx.enqueue_function[expand[stride]](
        batch.data,
        Int64(p),
        scratch.starts,
        Int64(rows),
        batch.offsets,
        scratch.info,
        grid_dim=max(1, (count + 127) // 128),
        block_dim=128,
    )
    ctx.enqueue_copy(scratch.host, scratch.info)
