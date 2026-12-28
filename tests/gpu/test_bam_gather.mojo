"""Gather arbitrary row orders and verify all native bytes and boundaries."""
from blazeseq import BamReader, DeviceBamBatch, DeviceBamGather
from max.gpu.host import DeviceContext
from std.testing import assert_equal, assert_raises, assert_true


def allocate(ctx: DeviceContext, size: Int, rows: Int) raises -> DeviceBamBatch:
    return DeviceBamBatch(
        ctx.enqueue_create_buffer[.uint8](size),
        ctx.enqueue_create_buffer[.int64](rows + 1),
    )


def main() raises:
    with DeviceContext() as ctx:
        var gather = DeviceBamGather(ctx)
        var ids = ctx.enqueue_create_buffer[.int64](1025)
        var host = ctx.enqueue_create_host_buffer[.int64](1025)
        for name in ["reads.bam", "long.bam", "edges.bam"]:
            var stream = BamReader(
                String("tests/test_data/alignment/") + name
            ).device_batches(ctx)
            var pending = stream.next_batch()
            var src = pending.take()
            var original = src.copy_to_host(ctx)
            var view = original.view()
            var n = 1025 if name == "reads.bam" else 3
            var size = 0
            for i in range(n):
                var j = len(view) - 1 - i % len(view)
                host[i] = Int64(j)
                size += len(view.encoded_record(j))
            ctx.enqueue_copy(ids, host)
            var small = allocate(ctx, 1, n)
            assert_equal(gather.gather_into(ctx, src, ids, n, small), size)
            assert_equal(small.num_bytes, 1)
            var dst = allocate(ctx, size, n)
            assert_equal(gather.gather_into(ctx, src, ids, n, dst), size)
            var result = dst.copy_to_host(ctx)
            var rows = result.view()
            assert_equal(len(rows), n)
            for i in range(n):
                assert_true(
                    rows.encoded_record(i) == view.encoded_record(Int(host[i]))
                )
            for bad in [-1, len(view)]:
                host[n - 1] = Int64(bad)
                ctx.enqueue_copy(ids, host)
                with assert_raises(contains="index"):
                    _ = gather.gather_into(ctx, src, ids, n, dst)
            with assert_raises(contains="count"):
                _ = gather.gather_into(ctx, src, ids, 1026, dst)
            with assert_raises(contains="offsets"):
                var short = allocate(ctx, size, n - 1)
                _ = gather.gather_into(ctx, src, ids, n, short)
            var alias = DeviceBamBatch(
                src.data.create_sub_buffer[.uint8](1, src.num_bytes - 1),
                ctx.enqueue_create_buffer[.int64](n + 1),
            )
            with assert_raises(contains="Overlapping"):
                _ = gather.gather_into(ctx, src, ids, n, alias)
            host[0] = 0
            ctx.enqueue_copy(ids, host)
            var corrupt = src.copy_to_host(ctx)
            corrupt.data.as_span()[0] ^= 1
            var invalid = corrupt.to_device(ctx)
            with assert_raises(contains="framing"):
                _ = gather.gather_into(ctx, invalid, ids, 1, dst)
            corrupt.offsets.as_span()[0] = -1
            var negative = corrupt.to_device(ctx)
            with assert_raises(contains="framing"):
                _ = gather.gather_into(ctx, negative, ids, 1, dst)
            var unchanged = dst.copy_to_host(ctx)
            assert_true(unchanged.data.as_span() == result.data.as_span())
            assert_true(unchanged.offsets.as_span() == result.offsets.as_span())
            assert_equal(gather.gather_into(ctx, src, ids, 0, dst), 0)
            assert_equal(dst.num_records, 0)
            var empty = dst.copy_to_host(ctx)
            assert_equal(len(empty.view()), 0)
