"""Gather length-prefixed BAM records without interpreting their fields."""

from std.sys import size_of
from max.gpu import global_idx, thread_idx, block_idx
from max.gpu.primitives import block
from max.gpu.host import DeviceContext, DeviceBuffer, HostBuffer
from .device import DeviceBamBatch
from .device_fields import _word

comptime TILE = 256
"""Number of threads per BAM gather tile."""
comptime Input = ImmPointer[Int64, ImmUntrackedOrigin]
"""Read-only device pointer to 64-bit gather inputs."""
comptime Output = MutPointer[Int64, MutUntrackedOrigin]
"""Writable device pointer to 64-bit gather results."""
comptime BytesIn = ImmPointer[Byte, ImmUntrackedOrigin]
"""Read-only device pointer to encoded BAM bytes."""


def _length(
    data: Span[Byte, _], offsets: Input, rows: Int, index: Int
) -> Int64:
    if index < 0 or index >= rows:
        return 0
    var a = Int(offsets[unsafe_offset=index])
    var b = Int(offsets[unsafe_offset=index + 1])
    if a < 0 or b > len(data) or b < 36 or a > b - 36:
        return 0
    if b - a - 4 > 2147483647 or _word(data, a) != b - a - 4:
        return 0
    return Int64(b - a)


def _scan(
    data: BytesIn,
    size: Int64,
    offsets: Input,
    rows: Int64,
    ids: Input,
    count: Int64,
    local: Output,
    totals: Output,
):
    var i = global_idx.x
    var n = Int64(0)
    if i < Int(count):
        n = _length(
            Span(unsafe_ptr=data, length=Int(size)),
            offsets,
            Int(rows),
            Int(ids[unsafe_offset=i]),
        )
        # One invalid row outweighs all valid lengths in this tile.
        if n == 0:
            n = -(Int64(1) << 40)
    var start = block.prefix_sum[
        dtype=DType.int64, block_size=TILE, exclusive=True
    ](val=n)
    if i < Int(count):
        local[unsafe_offset=i] = start
    if thread_idx.x == TILE - 1:
        totals[unsafe_offset=block_idx.x] = start + n


def _bases(totals: Output, tiles: Int64, result: Output):
    # A default input batch has at most 256 tile totals.
    var size = Int64(0)
    for i in range(Int(tiles)):
        var n = totals[unsafe_offset=i]
        if n < 0:
            result[unsafe_offset=0] = -1
            return
        totals[unsafe_offset=i] = size
        size += n
    result[unsafe_offset=0] = size


def _copy(
    data: BytesIn,
    offsets: Input,
    ids: Input,
    count: Int64,
    local: Input,
    bases: Input,
    result: Input,
    capacity: Int64,
    dst: MutPointer[Byte, MutUntrackedOrigin],
    out_offsets: Output,
):
    var size = result[unsafe_offset=0]
    if size < 0 or size > capacity:
        return
    var i = global_idx.x // 32
    var lane = thread_idx.x % 32
    if global_idx.x == 0:
        out_offsets[unsafe_offset=Int(count)] = size
    if i >= Int(count):
        return
    var row = Int(ids[unsafe_offset=i])
    var begin = Int(offsets[unsafe_offset=row])
    var end = Int(offsets[unsafe_offset=row + 1])
    var pos = local[unsafe_offset=i] + bases[unsafe_offset=i // TILE]
    if lane == 0:
        out_offsets[unsafe_offset=i] = pos
    for j in range(lane, end - begin, 32):
        dst[unsafe_offset=Int(pos) + j] = data[unsafe_offset=begin + j]


def _disjoint[
    a: DType, b: DType
](x: DeviceBuffer[a], y: DeviceBuffer[b]) raises:
    var start = Int(x.unsafe_ptr())
    var other = Int(y.unsafe_ptr())
    if (
        len(x)
        and len(y)
        and start < other + len(y) * size_of[Scalar[b]]()
        and other < start + len(x) * size_of[Scalar[a]]()
    ):
        raise Error("Overlapping BAM gather buffers")


struct DeviceBamGather(Movable):
    """Gather selected BAM rows into caller-owned device storage.

    Reserve count + 1 offset slots for count selected rows. For example,
    three rows require four offsets even when the byte buffer is large.
    Compare the returned byte count with the destination data capacity
    before using the result.
    """

    var _local: DeviceBuffer[.int64]
    var _tiles: DeviceBuffer[.int64]
    var _result: DeviceBuffer[.int64]
    var _host: HostBuffer[.int64]

    def __init__(out self, ctx: DeviceContext, max_records: Int = 65536) raises:
        """Allocate scratch for up to max_records selected rows per call. Allocate
        destination data and offsets separately.
        """
        if max_records < 1 or max_records > 2147483647:
            raise Error("Invalid BAM gather capacity")
        self._local = ctx.enqueue_create_buffer[.int64](max_records)
        self._tiles = ctx.enqueue_create_buffer[.int64](
            (max_records + TILE - 1) // TILE
        )
        self._result = ctx.enqueue_create_buffer[.int64](1)
        self._host = ctx.enqueue_create_host_buffer[.int64](1)

    def gather_into(
        mut self,
        ctx: DeviceContext,
        src: DeviceBamBatch,
        ids: DeviceBuffer[.int64],
        count: Int,
        mut dst: DeviceBamBatch,
    ) raises -> Int:
        """Gather the first count IDs. Return required bytes after
        synchronization.

        If the byte buffer is short, leave dst unchanged. Invalid IDs, framing
        or insufficient offset slots raise. Use separate, nonoverlapping
        buffers.

        If the result exceeds `len(dst.data)`, allocate that many bytes and
        retry with the same IDs. Supply at least count + 1 offsets on both
        attempts.
        """
        if count < 0 or count > len(ids) or count > len(self._local):
            raise Error("Invalid BAM gather count")
        if count >= len(dst.offsets):
            raise Error("Insufficient BAM gather offsets")
        if (
            src.num_records < 0
            or src.num_records >= len(src.offsets)
            or src.num_bytes < 0
            or src.num_bytes > len(src.data)
        ):
            raise Error("Invalid BAM gather source size")
        _disjoint(dst.data, dst.offsets)
        _disjoint(dst.data, src.data)
        _disjoint(dst.data, src.offsets)
        _disjoint(dst.data, ids)
        _disjoint(dst.offsets, src.data)
        _disjoint(dst.offsets, src.offsets)
        _disjoint(dst.offsets, ids)
        var tiles = (count + TILE - 1) // TILE
        if tiles:
            ctx.enqueue_function[_scan](
                src.data,
                Int64(src.num_bytes),
                src.offsets,
                Int64(src.num_records),
                ids,
                Int64(count),
                self._local,
                self._tiles,
                grid_dim=tiles,
                block_dim=TILE,
            )
        ctx.enqueue_function[_bases](
            self._tiles, Int64(tiles), self._result, grid_dim=1, block_dim=1
        )
        ctx.enqueue_function[_copy](
            src.data,
            src.offsets,
            ids,
            Int64(count),
            self._local,
            self._tiles,
            self._result,
            Int64(len(dst.data)),
            dst.data,
            dst.offsets,
            grid_dim=max(1, (count + 7) // 8),
            block_dim=TILE,
        )
        ctx.enqueue_copy(self._host, self._result)
        ctx.synchronize()
        var size = Int(self._host[0])
        if size < 0:
            raise Error("Invalid BAM gather index or record framing")
        if size <= len(dst.data):
            dst.num_bytes = size
            dst.num_records = count
        return size
