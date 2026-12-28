"""Transport encoded batches without interpreting tags or rebuilding rows."""
from std.testing import TestSuite, assert_equal, assert_raises, assert_true
from blazeseq import BamBatchView, BamReader, BamWriter, MemoryReader
from test_batches import _input, _saved
from test_boundaries import header, member


def test_transport() raises:
    var raw = _input(10)
    var cut = len(header()) + 2
    var src = member(List[Byte](raw[:cut]))
    src.extend(member(List[Byte](raw[cut:])))
    var batches = BamReader(MemoryReader(src^), capacity=1).batches(
        max_records=3
    )
    var data = List[Byte]()
    var offsets = List[Int64]()
    var pos = len(header())
    var h = batches.header().copy()
    var output = List[Byte]()
    with BamWriter(output, h) as writer:
        while case .some(var batch) = batches.next_batch():
            data.resize(batch.encoded_size(), 0)
            offsets.resize(len(batch) + 1, 0)
            batch.copy_encoded_into(Span(data), Span(offsets))
            var view = BamBatchView(Span(data), Span(offsets))
            assert_equal(len(view), len(batch))
            for i in range(len(view)):
                var encoded = view.encoded_record(i)
                for byte in encoded:
                    assert_equal(byte, raw[pos])
                    pos += 1
            writer.write_raw(view)
    assert_equal(pos, len(raw))
    var reader = BamReader(MemoryReader(output^))
    for i in range(10):
        assert_equal(
            String(reader.next_view().value().qname()), String(chr(65 + i))
        )
    assert_true(not reader.next_view())


def test_capacity_and_boundaries() raises:
    var batch = _saved()
    var data = List[Byte](length=batch.encoded_size(), fill=42)
    var offsets: List[Int64] = [8, 8, 8]
    with assert_raises():
        batch.copy_encoded_into(Span(data)[1:], Span(offsets))
    with assert_raises():
        batch.copy_encoded_into(Span(data), Span(offsets)[:2])
    assert_equal(data[0], Byte(42))
    assert_equal(offsets[0], Int64(8))
    batch.copy_encoded_into(Span(data), Span(offsets))
    with assert_raises():
        _ = BamBatchView(Span(data), Span(offsets)[:2])
    offsets[1] -= 1
    with assert_raises():
        _ = BamBatchView(Span(data), Span(offsets))
    offsets[1] = -1
    with assert_raises():
        _ = BamBatchView(Span(data), Span(offsets))


def test_indexed_batch_output() raises:
    from std.os import remove
    from blazeseq import Index, IndexFormat

    var path = String("tests/test_data/encoded-batch-output.bam")
    for staged in [False, True]:
        var batches = BamReader(
            "tests/test_data/alignment/indexed.bam"
        ).batches(max_records=2)
        with BamWriter(path, batches.header(), workers=2, index=True) as w:
            while case .some(var batch) = batches.next_batch():
                if staged:
                    var data = List[Byte](length=batch.encoded_size(), fill=0)
                    var offsets = List[Int64](length=len(batch) + 1, fill=0)
                    batch.copy_encoded_into(Span(data), Span(offsets))
                    w.write_raw(BamBatchView(Span(data), Span(offsets)))
                else:
                    w.write_raw(batch)
        var index = Index(path + ".bai")
        var expected = Index.build(path, format=IndexFormat.bai)
        assert_equal(index.unplaced_count().value(), 1)
        for i in range(len(expected)):
            var a = index.metadata(i).value()
            var b = expected.metadata(i).value()
            assert_equal(a.start.packed, b.start.packed)
            assert_equal(a.end.packed, b.end.packed)
            assert_equal(a.mapped, b.mapped)
        remove(path + ".bai")
        remove(path)


def test_deferred_validation() raises:
    from test_boundaries import body, frame

    var raw = _input(1)
    var bad = body()
    bad.extend(StringSpan("NMi").as_bytes())
    raw.extend(frame(bad))
    var batches = BamReader(decoded=MemoryReader(raw^)).batches()
    var pending = batches.next_batch()
    var batch = pending.take()
    var data = List[Byte](length=batch.encoded_size(), fill=0)
    var offsets = List[Int64](length=len(batch) + 1, fill=0)
    batch.copy_encoded_into(Span(data), Span(offsets))
    var view = BamBatchView(Span(data), Span(offsets))
    var output = List[Byte]()
    with BamWriter(output, batches.header()) as writer:
        with assert_raises():
            writer.write_raw(view)
    var reader = BamReader(MemoryReader(output^))
    assert_equal(String(reader.next_view().value().qname()), "A")
    assert_true(not reader.next_view())


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
