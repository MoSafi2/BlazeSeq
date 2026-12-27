"""Retain SAM rows and decoded fields across source and query boundaries."""

from blazeseq import (
    SamReader,
    SamWriter,
    BamReader,
    Index,
    Region,
    SamBatch,
    MemoryReader,
    DecodedBatch,
    AlignmentBatch,
)
from std.testing import TestSuite, assert_equal, assert_true, assert_raises

comptime ROOT = "tests/test_data/alignment/"
comptime A = "A\t4\t*\t0\t0\t*\t*\t0\t0\tACG\t!#I\tNM:i:2"
comptime B = "B\t4\t*\t0\t0\t*\t*\t0\t0\tT\t*"


def test_lines() raises:
    var stream = SamReader(
        MemoryReader(String(A + "\r\n" + B + "\n" + A)), capacity=1
    ).batches(max_records=2)
    var first = stream.next_batch()
    var last = stream.next_batch()
    assert_true(not stream.next_batch())
    var b: SamBatch = first.take()
    assert_equal(len(b), 2)
    assert_equal(String(b[1].qname()), "B")
    with assert_raises():
        _ = b[-1]
    var data = List[Byte](length=b.encoded_size(), fill=0)
    var offsets: List[Int64] = [9, 9, 9]
    with assert_raises():
        b.copy_encoded_into(Span(data), Span(offsets)[:2])
    assert_equal(data[0], Byte(0))
    b.copy_encoded_into(Span(data), Span(offsets))
    assert_true(Span(data) == StringSpan(A + "\n" + B + "\n").as_bytes())
    assert_equal(offsets[1], Int64(String(A).byte_length() + 1))
    var output = List[Byte]()
    with SamWriter(output, stream.header()) as w:
        w.write_raw(b)
        w.write_raw(last.value())
    assert_true(
        Span(output) == StringSpan(A + "\n" + B + "\n" + A + "\n").as_bytes()
    )


def test_decoded() raises:
    var src = SamReader(MemoryReader(String(A + "\n" + B + "\n" + A))).batches[
        decoded=True
    ]()
    var pending = src.next_batch()
    var batch: DecodedBatch = pending.take()
    assert_equal(len(batch), 3)
    assert_equal(String(batch[0].sequence()), "ACG")
    assert_equal(Int(batch[0].quality()[2]), 40)
    assert_equal(String(batch[1].sequence()), "T")
    assert_equal(len(batch[1].quality()), 0)
    assert_equal(batch[2].tag("NM").value().as_int(), 2)
    assert_equal(String(batch[2].sequence()), "ACG")
    assert_true(not src.next_batch())


def test_error_order() raises:
    with assert_raises():
        _ = SamReader(MemoryReader(String(A))).batches(max_records=0)
    var src = SamReader(MemoryReader(String(A + "\nbad\n"))).batches()
    assert_equal(len(src.next_batch().value()), 1)
    with assert_raises():
        _ = src.next_batch()
    assert_true(not src.next_batch())
    var broken = String(A + "\n" + B + "\tNM:i:x")
    var encoded = SamReader(MemoryReader(broken.copy())).batches()
    var b = encoded.next_batch()
    assert_equal(len(b.value()), 2)
    with assert_raises():
        b.value()[1].validate()
    var checked = SamReader(MemoryReader(broken^)).batches[decoded=True]()
    assert_equal(len(checked.next_batch().value()), 1)
    with assert_raises():
        _ = checked.next_batch()


def test_indexed_sam() raises:
    var path = String(ROOT + "indexed.sam.bgz")
    var r = SamReader.open_bgzf(path, workers=2, capacity=1)
    var idx = Index(path + ".csi")
    var regions: List[Region] = [
        Region("chr1", 0, 5),
        Region("chr1", 3, 6),
        Region("chr2", 99, 100),
    ]
    var plan = idx.plan(r.header(), regions)
    var hits = r.execute(plan).batches(max_records=2)
    var first = hits.next_batch()
    var second = hits.next_batch()
    assert_true(not hits.next_batch())
    assert_equal(String(first.value()[0].qname()), "one")
    assert_equal(String(first.value()[1].qname()), "two")
    assert_equal(String(second.value()[0].qname()), "other")
    var decoded = r.query_many(idx, regions).batches[decoded=True]()
    var b = decoded.next_batch()
    assert_equal(len(b.value()), 3)
    assert_equal(String(b.value()[2].reference_name()), "chr2")
    var tail = r.query_unmapped(idx).batches()
    assert_equal(String(tail.next_batch().value()[0].qname()), "tail")


def test_indexed_bam() raises:
    var path = String(ROOT + "indexed.bam")
    var r = BamReader(path, workers=2)
    var idx = Index(path + ".bai")
    var regions: List[Region] = [
        Region("chr1", 0, 5),
        Region("chr1", 3, 6),
        Region("chr2", 99, 100),
    ]
    var hits = r.query_many(idx, regions).batches(max_records=2)
    var first = hits.next_batch()
    var second = hits.next_batch()
    assert_true(not hits.next_batch())
    var b: AlignmentBatch = first.take()
    assert_equal(len(b), 2)
    assert_equal(String(b[1].qname()), "two")
    assert_equal(String(second.value()[0].qname()), "other")
    var decoded = r.query_many(idx, regions).batches[decoded=True]()
    var result = decoded.next_batch()
    assert_equal(len(result.value()), 3)
    assert_equal(String(result.value()[2].reference_name()), "chr2")
    var tail = r.query_unmapped(idx).batches()
    assert_equal(String(tail.next_batch().value()[0].qname()), "tail")


def test_query_window_reuse() raises:
    var path = String(ROOT + "indexed.bam")
    var r = BamReader(path)
    var idx = Index(path + ".csi")
    var stream = r.query(idx, Region("chr1", 0, 100000)).batches(max_records=1)
    var seen = 0
    for batch in stream:
        assert_equal(len(batch), 1)
        assert_equal(batch.encoded_size(), len(batch[0]._data) + 4)
        var raw = List[Byte](length=batch.encoded_size(), fill=0)
        var offsets: List[Int64] = [1, 1]
        batch.copy_encoded_into(Span(raw), Span(offsets))
        assert_true(Span(raw)[4:] == batch[0]._data)
        seen += 1
    assert_equal(seen, 6)
    assert_true(not stream.next_batch())
    var empty = r.query(idx, Region("chr1", 0, 0)).batches()
    assert_true(not empty.next_batch())


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
