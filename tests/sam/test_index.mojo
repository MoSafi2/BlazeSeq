"""BAI and CSI interoperability for BGZF SAM with records spanning 23-byte members."""

from blazeseq.alignment import SAM
from blazeseq import (
    SamReader,
    Index,
    IndexBuilder,
    Region,
    SamQuery,
    BamReader,
    IndexFormat,
    AlignmentRecord,
    DecodedAlignment,
    AlignmentQueryPlan,
    BgzfReader,
    FileReader,
    MemoryReader,
    VirtualOffset,
    Seekable,
    Tellable,
)
from blazeseq.io import Reader, ByteSink
from std.pathlib import Path
from std.testing import TestSuite, assert_equal, assert_raises, assert_true

comptime ROOT = "tests/test_data/alignment/"
comptime SOURCE = ROOT + "indexed.sam.bgz"
comptime HD = "@HD\tVN:1.6\tSO:coordinate\n"
comptime SQ = "@SQ\tSN:r\tLN:1000\n"
comptime TAIL = "tail\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*"


def _check(index: Index, workers: Int, expected: IndexFormat = .csi) raises:
    assert_true(index.format() == expected)
    assert_equal(len(index), 2)
    assert_equal(index.unplaced_count().value(), UInt64(1))
    var sam = SamReader.open_bgzf(SOURCE, workers=workers, capacity=1)
    var a = index.metadata(0).value()
    var b = index.metadata(1).value()
    assert_equal(a.mapped, UInt64(5))
    assert_equal(a.unmapped, UInt64(1))
    assert_equal(b.mapped, UInt64(1))
    assert_true(a.end == b.start)
    sam.seek(a.start)
    assert_equal(String(sam.next_view().value().qname()), "one")
    sam.seek(b.end)
    assert_equal(String(sam.next_view().value().qname()), "tail")
    for start, expected in [
        (0, "one"),
        (4, "onetwo"),
        (5, ""),
        (16384, "skip"),
        (20010, "skip"),
        (20011, ""),
        (30002, "del"),
        (39999, "ins"),
        (40000, ""),
        (49999, "placed"),
        (50000, ""),
    ]:
        var names = String()
        var hits = sam.query(index, "chr1", start, start + 1)
        while case .some(row) = hits.next_view():
            names.write(row.qname())
        assert_equal(names, expected)
    var windows: List[Region] = [
        Region("chr2", 99, 100),
        Region("chr1", 4, 5),
        Region("chr1", 0, 5),
        Region("chr1", 0, 5),
    ]
    var union_hits = sam.query_many(index, windows)
    var record = AlignmentRecord[SAM]()
    var decoded = DecodedAlignment()
    assert_true(union_hits.read_into(record))
    assert_true(union_hits.read_into(decoded))
    assert_equal(String(union_hits.next_view().value().qname()), "other")
    assert_true(not union_hits.next_view())
    assert_equal(String(record.qname()), "one")
    assert_equal(String(decoded.qname()), "two")
    var tail = sam.query_unmapped(index)
    assert_equal(String(tail.next_view().value().qname()), "tail")
    assert_true(not tail.next_view())
    var both = sam.query_unmapped(index, include_placed=True)
    assert_equal(String(both.next_view().value().qname()), "placed")
    assert_equal(String(both.next_view().value().qname()), "tail")
    assert_true(not both.next_view())


def test_interoperability() raises:
    for workers in [1, 3]:
        _check(Index.build(SOURCE), workers, .bai)
        _check(Index.build(SOURCE, format=.csi), workers)
        _check(Index.build(SOURCE, format=.bai), workers, .bai)
        _check(Index(SOURCE + ".bai"), workers, .bai)
        _check(Index.discover(SOURCE), workers)
        _check(Index(ROOT + "indexed.noodles.csi"), workers)


def _plan() raises -> AlignmentQueryPlan:
    var sam = SamReader.open_bgzf(SOURCE)
    var idx = Index.build(SOURCE)
    return idx.plan(sam.header(), Region("chr1", 0, 5))


def test_reuse() raises:
    var a = SamReader.open_bgzf(SOURCE)
    var b = SamReader.open_bgzf(SOURCE, workers=2)
    var plan = _plan()
    var left = a.execute(plan)
    var right = b.execute(plan)
    for expected in ["one", "two"]:
        assert_equal(String(left.next_record().value().qname()), expected)
        assert_equal(String(right.next_decoded().value().qname()), expected)
    assert_true(not left.next_view())
    assert_true(not right.next_view())
    var hits: SamQuery[BgzfReader[FileReader], origin_of(a)] = a.query(
        Index.build(SOURCE), Region("chr1", 0, 5)
    )
    var names = String()
    for hit in hits.views():
        names.write(hit.qname())
    assert_equal(names, "onetwo")
    var bam = BamReader(ROOT + "indexed.bam")
    with assert_raises(contains="format"):
        _ = bam.execute(plan)
    var other = Index.build(ROOT + "indexed.bam").plan_unmapped()
    with assert_raises(contains="format"):
        _ = a.execute(other)


@fieldwise_init
struct _Stream(Reader):
    comptime requires_init = True
    var source: FileReader

    def read_into(mut self, mut dst: Some[ByteSink]) raises:
        self.source.read_into(dst)


def test_forward_only() raises:
    var stream = SamReader(BgzfReader(_Stream(FileReader(Path(SOURCE)))))
    _check(Index.build(stream, format=.auto), 1, .bai)
    assert_true(not stream.next_view())
    var sam = SamReader(BgzfReader(_Stream(FileReader(Path(SOURCE)))))
    comptime assert conforms_to(type_of(sam), Tellable)
    comptime assert not conforms_to(type_of(sam), Seekable)
    var builder = IndexBuilder(sam.header(), format=.csi)
    var start = sam.tell()
    while case .some(row) = sam.next_view():
        var end = sam.tell()
        builder.add(row, start, end)
        start = end
    _check(builder^.finish(), 1)


def test_chunk_ends_inside_row() raises:
    var reader = SamReader.open_bgzf(SOURCE, workers=4)
    var index = Index.build(reader)
    var plan = index.plan(reader.header(), Region("chr1", 0, 5))
    plan._chunks[0].end = plan._chunks[0].start + 1
    var hits = reader.execute(plan)
    with assert_raises(contains="inside"):
        _ = hits.next_view()
    with assert_raises(contains="earlier failure"):
        _ = hits.next_decoded()
    # Discarding the bad cursor allows an independent seek.
    var valid = reader.query(index, "chr1", 0, 5)
    assert_equal(String(valid.next_view().value().qname()), "one")


def test_validation() raises:
    var reader = SamReader.open_bgzf(SOURCE)
    with assert_raises(contains="format"):
        _ = reader.query(Index.build(ROOT + "indexed.bam"), "chr1", 0, 1)
    for name in ["reads.sam", "reads.sam.gz"]:
        with assert_raises(contains="BGZF"):
            _ = Index.build(ROOT + name)
    with assert_raises(contains="SO:coordinate"):
        _ = Index.build(ROOT + "reads.sam.bgz")
    var sam = SamReader.open_bgzf(SOURCE)
    var idx = Index.discover(SOURCE)
    with assert_raises(contains="Unknown"):
        _ = sam.query(idx, "missing", 0, 1)
    with assert_raises(contains="invalid"):
        _ = sam.query(idx, "chr1", 4, 3)
    var empty = sam.query(idx, "chr1", 5, 5)
    assert_true(not empty.next_view())
    var wrong = SamReader.open_bgzf(ROOT + "reads.sam.bgz")
    # Same reference count alone cannot identify a file. Use a one-entry index.
    var single = SamReader(MemoryReader(HD + SQ))
    var builder = IndexBuilder(single.header(), format=.csi)
    var one = builder^.finish()
    assert_true(one.is_csi())
    assert_true(not one.metadata(0))
    with assert_raises(contains="count"):
        _ = wrong.query_unmapped(one)


def test_invalid_streams() raises:
    var row = String("x\t0\tr\t2\t60\t1M\t*\t0\t0\tA\t*\n")
    for text, reason in [
        (HD + SQ + row + "y\t0\tr\t1\t60\t1M\t*\t0\t0\tA\t*", "order"),
        (HD + SQ + TAIL + "\n" + row, "tail"),
        (HD + "x\t4\tr\t0\t0\t*\t*\t0\t0\t*\t*", "reference"),
        (HD + "x\t5\t*\t0\t0\t*\tr\t1\t0\t*\t*", "mate reference"),
    ]:
        var r = SamReader(MemoryReader(text.copy()))
        var builder = IndexBuilder(r.header())
        var pos = 0
        with assert_raises(contains=reason):
            while case .some(view) = r.next_view():
                builder.add(
                    view, VirtualOffset(0, pos), VirtualOffset(0, pos + 1)
                )
                pos += 1
        with assert_raises(contains="failed"):
            _ = builder^.finish()


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
