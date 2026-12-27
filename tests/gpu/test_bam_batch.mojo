"""Exercise the native BAM layout through actual device storage."""
from blazeseq import (
    DeviceBamBatch,
    BamReader,
    BamWriter,
    MemoryReader,
    StagedBamBatch,
)
from max.gpu.host import DeviceContext
from std.sys import has_accelerator
from std.testing import TestSuite, assert_equal, assert_raises, assert_true


def test_device_bam() raises:
    with DeviceContext() as ctx:
        for name in ["reads.bam", "long.bam"]:
            var path = String("tests/test_data/alignment/") + name
            var batches = BamReader(path, workers=2).batches(max_records=2)
            var h = batches.header().copy()
            var output = List[Byte]()
            with BamWriter(output, h) as writer:
                while case .some(var batch) = batches.next_batch():
                    var device = batch.to_device(ctx)
                    var restored = device.copy_to_host(ctx)
                    var view = restored.view()
                    assert_equal(len(view), len(batch))
                    for i in range(len(view)):
                        var row = view.row(i, h)
                        assert_equal(
                            String(row.qname()), String(batch[i].qname())
                        )
                    writer.write_raw(view)
                    restored.offsets.as_span()[0] = 4
                    with assert_raises():
                        _ = restored.view()
            var expected = BamReader(path)
            var actual = BamReader(MemoryReader(output^))
            while case .some(row) = expected.next_view():
                var other = actual.next_view().value()
                assert_equal(String(row.qname()), String(other.qname()))
                assert_equal(len(row.cigar()), len(other.cigar()))
            assert_true(not actual.next_view())


def _input(count: Int) raises -> List[Byte]:
    var src = BamReader("tests/test_data/alignment/reads.bam")
    var data = List[Byte]()
    with BamWriter(data, src.header()) as writer:
        var row = src.next_view().value().to_record()
        for _ in range(count):
            writer.write_raw(row)
    return data^


def test_retain_and_reuse() raises:
    _retain_and_reuse(False)
    _retain_and_reuse(True)


def _retain_and_reuse(gpu: Bool) raises:
    with DeviceContext() as ctx:
        var stream = BamReader(
            MemoryReader(_input(23)), workers=2
        ).device_batches(ctx, gpu_framing=gpu, max_records=4, pinned_bytes=8192)
        var h = stream.header().copy()
        var saved = List[DeviceBamBatch]()
        while case .some(var batch) = stream.next_batch():
            saved.append(batch^)
        assert_equal(len(saved), 6)
        assert_true(not stream.missing_eof_marker())
        for i in range(len(saved)):
            var restored = saved[i].copy_to_host(ctx)
            var view = restored.view()
            assert_equal(len(view), 3 if i == 5 else 4)
            view.row(0, h).validate()
        var second = BamReader(MemoryReader(_input(9))).device_batches(
            ctx, gpu_framing=gpu, max_records=4, pinned_bytes=8192
        )
        var n = 0
        while second.read_into(saved[0]):
            n += saved[0].num_records
        assert_equal(n, 9)
        assert_equal(saved[0].num_records, 1)
        var last = saved[0].copy_to_host(ctx)
        assert_equal(len(last.view()), 1)
        if not gpu:
            assert_equal(len(saved[0].offsets), 5)


def test_capacity_retry() raises:
    _capacity_retry(False)
    _capacity_retry(True)


def _capacity_retry(gpu: Bool) raises:
    with DeviceContext() as ctx:
        var stream = BamReader(
            "tests/test_data/alignment/long.bam", capacity=1
        ).device_batches(ctx, gpu_framing=gpu, pinned_bytes=128)
        with assert_raises(contains="pinned bytes"):
            _ = stream.next_batch()
        with assert_raises():
            stream.increase_pinned_limit(128)
        stream.increase_pinned_limit(4 * 1024 * 1024)
        var pending = stream.next_batch()
        var restored = pending.value().copy_to_host(ctx)
        assert_equal(
            len(restored.view().row(0, stream.header()).cigar()), 65536
        )
        assert_true(not stream.next_batch())


def test_error_order() raises:
    _error_order(False)
    _error_order(True)


def _error_order(gpu: Bool) raises:
    with DeviceContext() as ctx:
        var data = _input(3)
        data.resize(len(data) - 1, 0)
        var stream = BamReader(MemoryReader(data^)).device_batches(
            ctx, gpu_framing=gpu, pinned_bytes=8192
        )
        var batch = stream.next_batch()
        assert_equal(batch.value().num_records, 3)
        with assert_raises():
            _ = stream.next_batch()
        with assert_raises():
            _ = stream.next_batch()


def test_byte_budget_and_early_exit() raises:
    with DeviceContext() as ctx:
        var probe = BamReader(MemoryReader(_input(1))).batches()
        var size = probe.next_batch().value().encoded_size()
        var budget = 2 * (size + 16)
        var stream = BamReader(MemoryReader(_input(7))).device_batches(
            ctx, max_records=16, pinned_bytes=budget
        )
        var n = 0
        while case .some(var batch) = stream.next_batch():
            assert_equal(batch.num_records, 1)
            assert_equal(batch.num_bytes, size)
            n += 1
        assert_equal(n, 7)
        for i in range(2):
            ref buffers = stream._slots[i].storage.value()
            assert_equal(
                len(buffers.data) + 8 * len(buffers.offsets), budget // 2
            )
        with assert_raises():
            _ = BamReader(MemoryReader(_input(1))).device_batches(
                ctx, max_records=0
            )
        with assert_raises():
            _ = BamReader(MemoryReader(_input(1))).device_batches(
                ctx, pinned_bytes=0
            )
        var empty = BamReader(MemoryReader(_input(0))).device_batches(ctx)
        assert_true(not empty.next_batch())
        var retained = _first(ctx)
        var host = retained.copy_to_host(ctx)
        assert_equal(len(host.view()), 2)


def _first(ctx: DeviceContext) raises -> DeviceBamBatch:
    var stream = BamReader(MemoryReader(_input(9))).device_batches(
        ctx, max_records=2, pinned_bytes=8192
    )
    var result = stream.next_batch()
    return result.take()


def test_stream_ordered_reuse() raises:
    _stream_ordered_reuse(False)
    _stream_ordered_reuse(True)


def _stream_ordered_reuse(gpu: Bool) raises:
    # Queue device reads without waiting between uploads. Each payload has a
    # distinct name, and varying lengths also exercise destination growth.
    from blazeseq import AlignmentHeader, DecodedAlignment

    var raw = List[Byte]()
    var h = AlignmentHeader.parse("@HD\tVN:1.6\n")
    with BamWriter(raw, h) as writer:
        var row = DecodedAlignment()
        for i in range(64):
            row.set_qname(String(i) + "x" * (i % 7))
            writer.write(row)
    with DeviceContext() as ctx:
        var stream = BamReader(MemoryReader(raw^)).device_batches(
            ctx, gpu_framing=gpu, max_records=1, pinned_bytes=256
        )
        var pending = stream.next_batch()
        var dst = pending.take()
        var queued = List[StagedBamBatch]()
        while True:
            var data = ctx.enqueue_create_host_buffer[.uint8](dst.num_bytes)
            var offsets = ctx.enqueue_create_host_buffer[.int64](2)
            ctx.enqueue_copy(
                data, dst.data.create_sub_buffer[.uint8](0, dst.num_bytes)
            )
            ctx.enqueue_copy(
                offsets, dst.offsets.create_sub_buffer[.int64](0, 2)
            )
            queued.append(StagedBamBatch(data^, offsets^))
            if not stream.read_into(dst):
                break
        ctx.synchronize()
        assert_equal(len(queued), 64)
        for i in range(len(queued)):
            var view = queued[i].view()
            assert_equal(
                String(view.row(0, h).qname()), String(i) + "x" * (i % 7)
            )


def _word(mut data: List[Byte], n: Int):
    for i in range(4):
        data.append(Byte((n >> (8 * i)) & 255))


def _row() -> List[Byte]:
    var row = List[Byte]()
    _word(row, 34)
    row.resize(36, 0)
    for i in [4, 8, 24, 28]:
        for j in range(4):
            row[i + j] = 255
    row[12] = 2
    row[18] = 4
    row.extend([42, 0])
    return row^


def test_truncated_refill_preserves_last_batch() raises:
    for gpu in [False, True]:
        var raw: List[Byte] = [66, 65, 77, 1, 0, 0, 0, 0, 0, 0, 0, 0]
        var row = _row()
        raw.extend(Span(row))
        row[36] = 88
        raw.extend(Span(row)[:37])
        with DeviceContext() as ctx:
            var stream = BamReader(
                decoded=MemoryReader(raw^), capacity=1
            ).device_batches(
                ctx, gpu_framing=gpu, max_records=1, pinned_bytes=8192
            )
            var first = stream.next_batch()
            var dst = first.take()
            var before = dst.copy_to_host(ctx)
            with assert_raises(contains="Truncated"):
                _ = stream.read_into(dst)
            var after = dst.copy_to_host(ctx)
            assert_equal(dst.num_records, 1)
            assert_equal(dst.num_bytes, 38)
            assert_true(before.data.as_span() == after.data.as_span())
            assert_true(before.offsets.as_span() == after.offsets.as_span())


def test_gpu_recovery_and_limits() raises:
    # A real B:C array containing consecutive plausible records in three tiles.
    var raw: List[Byte] = [66, 65, 77, 1, 0, 0, 0, 0, 0, 0, 0, 0]
    var row = _row()
    var big = row.copy()
    big[0] = 252
    big[1] = 127
    big.extend([90, 90, 66, 67])
    _word(big, 32768 - 46)
    for pos in [8192, 16384, 24576]:
        big.resize(pos, 0)
        big.extend(Span(row))
        big.extend(Span(row))
    big.resize(32768, 0)
    raw.extend(Span(row))
    raw.extend(Span(big))
    for _ in range(500):
        raw.extend(Span(row))
    # Invalid size after complete records must surface on the next call.
    _word(raw, 0)
    with DeviceContext() as ctx:
        var limited = BamReader(
            decoded=MemoryReader(raw.copy()), capacity=1, max_capacity=1024
        ).device_batches(ctx, gpu_framing=True, pinned_bytes=131072)
        assert_equal(limited.next_batch().value().num_records, 1)
        with assert_raises(contains="capacity"):
            _ = limited.next_batch()
        var src = BamReader(decoded=MemoryReader(raw^), capacity=1)
        _ = src.next_view()
        var stream = src^.device_batches(
            ctx, gpu_framing=True, pinned_bytes=131072
        )
        var pending = stream.next_batch()
        var host = pending.value().copy_to_host(ctx)
        var view = host.view()
        assert_equal(len(view), 501)
        assert_true(view.encoded_record(0) == Span(big))
        for i in range(1, len(view)):
            assert_true(view.encoded_record(i) == Span(row))
        with assert_raises(contains="layout"):
            _ = stream.next_batch()
        with assert_raises():
            _ = stream.next_batch()


def test_file_windows() raises:
    from std.os import remove
    from blazeseq import BgzfBackend

    var path = String("tests/test_data/bam-gpu-windows.bam")
    var data = _input(100000)
    with open(path, "w") as f:
        f.write_bytes(data)
    with DeviceContext() as ctx:
        # Drain the first member through scalar input before switching paths.
        for backend in [BgzfBackend.auto, BgzfBackend.zlib]:
            var reader = BamReader(path, workers=4, backend=backend)
            _ = reader.next_view()
            var stream = reader^.device_batches(
                ctx, gpu_framing=True, pinned_bytes=4 * 1024 * 1024
            )
            var seen = 1
            while case .some(var batch) = stream.next_batch():
                var host = batch.copy_to_host(ctx)
                seen += len(host.view())
            assert_equal(seen, 100000)
            assert_true(not stream.missing_eof_marker())

        # Shorten the stream after a valid data member, dropping just the EOF marker.
        data.resize(len(data) - 28, 0)
        with open(path, "w") as f:
            f.write_bytes(data)
        var no_marker = BamReader(path, workers=2).device_batches(
            ctx, gpu_framing=True
        )
        while no_marker.next_batch():
            pass
        assert_true(no_marker.missing_eof_marker())

        # Break a member CRC after more than one upload. Later jobs may
        # complete, but only records before the corrupt block may escape.
        var pos = 0
        for _ in range(24):
            pos += 1 + Int(data[pos + 16]) + 256 * Int(data[pos + 17])
        var end = pos + 1 + Int(data[pos + 16]) + 256 * Int(data[pos + 17])
        data[end - 8] ^= 1
        with open(path, "w") as f:
            f.write_bytes(data)
        var reference = BamReader(path)
        var expected = 0
        with assert_raises():
            while reference.next_view():
                expected += 1
        assert_true(expected > 0 and expected < 100000)
        for workers in [1, 4]:
            var broken = BamReader(path, workers=workers).device_batches(
                ctx, gpu_framing=True
            )
            var got = 0
            with assert_raises(contains="BGZF"):
                while case .some(var batch) = broken.next_batch():
                    got += batch.num_records
            assert_equal(got, expected)
            with assert_raises():
                _ = broken.next_batch()
    remove(path)


def main() raises:
    comptime assert has_accelerator(), "GPU tests require an accelerator"
    TestSuite.discover_tests[__functions_in_module()]().run()
