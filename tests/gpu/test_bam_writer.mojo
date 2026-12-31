"""Device batches use the same checked CPU writer and index builder."""
from std.os import remove
from std.testing import TestSuite, assert_equal, assert_raises, assert_true
from max.gpu.host import DeviceContext
from blazeseq import (
    BamReader,
    BamWriter,
    SamWriter,
    IndexFormat,
    Index,
    DeviceBamGather,
)
from blazeseq.io.readers import _FileReader


def test_rewrite() raises:
    with DeviceContext() as ctx:
        for name in ["reads.bam", "long.bam", "edges.bam", "indexed.bam"]:
            var path = String("tests/test_data/alignment/") + name
            var cpu = BamReader(path).batches()
            var expected = List[Byte]()
            with BamWriter(expected, cpu.header()) as w:
                while case .some(var batch) = cpu.next_batch():
                    w.write_raw(batch)
            for nested in [False, True]:
                var stream = BamReader(path).device_batches(ctx, max_records=3)
                var actual = List[Byte]()
                with BamWriter(actual, stream.header()) as w:
                    var pending = stream.next_batch()
                    var batch = pending.take()
                    if nested:
                        with w.device_batches(ctx) as sink:
                            while True:
                                sink.write_raw(batch)
                                if not stream.read_into(batch):
                                    break
                    else:
                        while True:
                            w.write_raw(batch, ctx)
                            if not stream.read_into(batch):
                                break
                assert_true(expected == actual)


def test_checks_and_empty() raises:
    with DeviceContext() as ctx:
        var stream = BamReader(
            "tests/test_data/alignment/reads.bam"
        ).device_batches(ctx)
        var pending = stream.next_batch()
        var src = pending.take()
        var raw = src.copy_to_host(ctx)
        var dst = raw.to_device(ctx)
        var output = List[Byte]()
        with SamWriter(output, stream.header()) as sam:
            with assert_raises(contains="SAM"):
                sam.write_raw(src, ctx)
        output.clear()
        with BamWriter(output, stream.header()) as w:
            var gather = DeviceBamGather(ctx)
            var ids = ctx.enqueue_create_buffer[.int64](1)
            _ = gather.gather_into(ctx, src, ids, 0, dst)
            w.write_raw(dst, ctx)
            with w.device_batches(ctx) as sink:
                sink.write_raw(dst)
            dst.num_bytes = len(dst.data) + 1
            with assert_raises(contains="extent"):
                w.write_raw(dst, ctx)
            w.write_raw(src, ctx)
        raw.offsets.as_span()[0] = 1
        var bad = raw.to_device(ctx)
        var rejected = List[Byte]()
        with assert_raises(contains="offset"):
            with BamWriter(rejected, stream.header()) as w:
                w.write_raw(bad, ctx)
        raw.offsets.as_span()[0] = 0
        raw.data.as_span()[36] = 64
        var invalid = raw.to_device(ctx)
        with assert_raises():
            with BamWriter(rejected, stream.header()) as w:
                w.write_raw(invalid, ctx)
                w.flush()
        var expected = List[Byte]()
        var cpu = BamReader("tests/test_data/alignment/reads.bam").batches()
        with BamWriter(expected, cpu.header()) as w:
            while case .some(var batch) = cpu.next_batch():
                w.write_raw(batch)
        assert_true(output == expected)


def test_index() raises:
    with DeviceContext() as ctx:
        for fmt in [IndexFormat.bai, IndexFormat.csi]:
            var path = String("tests/test_data/device-output.bam")
            var stream = BamReader(
                "tests/test_data/alignment/indexed.bam"
            ).device_batches(ctx, max_records=2)
            with BamWriter(
                path, stream.header(), workers=2, index=True, index_format=fmt
            ) as w:
                with w.device_batches(ctx) as sink:
                    var first = True
                    while case .some(var batch) = stream.next_batch():
                        sink.write_raw(batch)
                        if first:
                            sink.flush()
                            first = False
            var sidecar = path + String(
                ".bai" if fmt == IndexFormat.bai else ".csi"
            )
            var index = Index.build(path, format=fmt)
            index.write(path + ".expected")
            var left = _FileReader(sidecar)
            var right = _FileReader(path + ".expected")
            assert_true(left.read_bytes() == right.read_bytes())
            remove(path + ".expected")
            remove(sidecar)
            remove(path)


def test_buffered_flush_and_mixed_writes() raises:
    with DeviceContext() as ctx:
        var stream = BamReader(
            "tests/test_data/alignment/reads.bam"
        ).device_batches(ctx, max_records=1)
        var first = stream.next_batch()
        var second = stream.next_batch()
        var actual = List[Byte]()
        with BamWriter(actual, stream.header()) as w:
            w.write_raw(first.value(), ctx)
            with w.device_batches(ctx) as sink:
                sink.flush()
                sink.write_raw(second.value())
                sink.write_raw(first.value())
                sink.flush()
                sink.flush()
                sink.write_raw(second.value())
            w.write_raw(first.value(), ctx)
        var expected = List[Byte]()
        with BamWriter(expected, stream.header()) as w:
            w.write_raw(first.value(), ctx)
            w.flush()
            w.write_raw(second.value(), ctx)
            w.write_raw(first.value(), ctx)
            w.flush()
            w.write_raw(second.value(), ctx)
            w.write_raw(first.value(), ctx)
        assert_true(actual == expected)


def test_direct_device_and_cpu_order() raises:
    with DeviceContext() as ctx:
        var path = String("tests/test_data/alignment/reads.bam")
        var stream = BamReader(path).device_batches(ctx, max_records=1)
        var cpu = BamReader(path)
        var first = cpu.next_view().value().to_record()
        var bytes = List[Byte]()
        with BamWriter(bytes, stream.header()) as w:
            while case .some(var batch) = stream.next_batch():
                w.write_raw(batch, ctx)
                w.write_raw(first)
        var expected = List[Byte]()
        var reader = BamReader(path)
        with BamWriter(expected, reader.header()) as w:
            while case .some(row) = reader.next_view():
                w.write_raw(row)
                w.write_raw(first)
        assert_true(bytes == expected)


def test_delayed_failure() raises:
    with DeviceContext() as ctx:
        var stream = BamReader(
            "tests/test_data/alignment/reads.bam"
        ).device_batches(ctx)
        var pending = stream.next_batch()
        var src = pending.take()
        var host = src.copy_to_host(ctx)
        host.offsets.as_span()[0] = 1
        var bad = host.to_device(ctx)
        for action in range(3):
            var data = List[Byte]()
            var submitted = False
            with assert_raises(contains="offset"):
                with BamWriter(data, stream.header()) as w:
                    with w.device_batches(ctx) as sink:
                        sink.write_raw(bad)
                        submitted = True
                        if action == 1:
                            sink.flush()
                        elif action == 2:
                            sink.write_raw(src)
            assert_true(submitted)


def test_failed_final_batch_skips_index() raises:
    with DeviceContext() as ctx:
        var path = String("tests/test_data/device-invalid-output.bam")
        var stream = BamReader(
            "tests/test_data/alignment/indexed.bam"
        ).device_batches(ctx, max_records=1)
        var pending = stream.next_batch()
        var host = pending.value().copy_to_host(ctx)
        host.offsets.as_span()[0] = 1
        var bad = host.to_device(ctx)
        with assert_raises(contains="offset"):
            with BamWriter(
                path, stream.header(), index=True, index_format=.bai
            ) as w:
                with w.device_batches(ctx) as sink:
                    sink.write_raw(pending.value())
                    sink.write_raw(bad)
        with assert_raises():
            _ = _FileReader(path + ".bai")
        remove(path)


def test_body_error() raises:
    with DeviceContext() as ctx:
        var stream = BamReader(
            "tests/test_data/alignment/reads.bam"
        ).device_batches(ctx)
        var pending = stream.next_batch()
        var data = List[Byte]()
        with assert_raises(contains="application failure"):
            with BamWriter(data, stream.header()) as w:
                with w.device_batches(ctx) as sink:
                    sink.write_raw(pending.value())
                    raise Error("application failure")
        var expected = List[Byte]()
        with BamWriter(expected, stream.header()) as w:
            w.write_raw(pending.value(), ctx)
        assert_true(data == expected)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
