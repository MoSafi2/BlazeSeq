from blazeseq import BamReader, BamRegion, BamIndex, VirtualOffset, MemoryReader
from std.testing import TestSuite, assert_equal, assert_true, assert_raises

comptime ROOT = "tests/test_data/alignment/"
comptime BAM = ROOT + "indexed.bam"


def test_intervals() raises:
    for workers in [1, 4]:
        _intervals(workers)


def _intervals(workers: Int) raises:
    for suffix in [".bai", ".csi"]:
        var idx = BamIndex(BAM + suffix)
        assert_equal(len(idx), 2)
        assert_equal(idx.is_csi(), suffix == ".csi")
        assert_equal(idx.unplaced_count().value(), UInt64(1))
        var b = BamReader(BAM, capacity=1, workers=workers)
        assert_equal(b.workers(), workers)
        b.load_index(BAM + suffix)
        for start, expected in [
            (0, "one"),
            (4, "onetwo"),
            (5, ""),
            (6, ""),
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
            for row in b.query("chr1", start, start + 1):
                names += String(row.qname())
            assert_equal(names, expected)
        var windows: List[BamRegion] = [
            BamRegion("chr2", 99, 100),
            BamRegion("chr1", 3, 6),
            BamRegion("chr1", 0, 5),
            BamRegion("chr1", 0, 5),
        ]
        var q = b.query_many(windows)
        var saved = q.next_record()
        assert_equal(String(q.next_view().value().qname()), "two")
        assert_equal(String(q.next_view().value().qname()), "other")
        assert_true(not q.next_view())
        assert_equal(String(saved.value().view().qname()), "one")
        var tail = b.query_unmapped()
        assert_equal(String(tail.next_view().value().qname()), "tail")
        assert_true(not tail.next_view())
        var all_unmapped = b.query_unmapped(include_placed=True)
        assert_equal(String(all_unmapped.next_view().value().qname()), "placed")
        assert_equal(String(all_unmapped.next_view().value().qname()), "tail")
        assert_true(not all_unmapped.next_view())


def test_validation() raises:
    var b = BamReader(BAM)
    var q = b.query("chr1", 0, 0)
    assert_true(not q.next_view())
    with assert_raises():
        _ = b.query("chr1", -1, 1)
    with assert_raises():
        _ = b.query("chr1", 2, 1)
    with assert_raises():
        _ = b.query("unknown", 0, 1)
    with assert_raises():
        _ = BamIndex(BAM + ".bai", max_bytes=8)
    with assert_raises():
        _ = BamIndex(BAM)
    with assert_raises():
        _ = BamIndex(ROOT + "truncated.bam")
    with assert_raises():
        _ = VirtualOffset(0, 65536)
    with assert_raises():
        b.seek(VirtualOffset(0))
    with assert_raises():
        b.seek(VirtualOffset(999999, 0))
    var f = open(BAM, "r")
    var m = BamReader(MemoryReader(f.read_bytes()))
    with assert_raises():
        _ = m.query("chr1", 0, 1)
    m.load_index(BAM + ".bai")
    var first = m.query("chr1", 0, 1)
    assert_equal(String(first.next_view().value().qname()), "one")


def test_seek() raises:
    for workers in [1, 4]:
        _seek(workers)


def _seek(workers: Int) raises:
    for file in ["reads.bam", "long.bam", "edges.bam"]:
        for size in [1, 32, 65536]:
            var b = BamReader(ROOT + file, capacity=size, workers=workers)
            if file != "reads.bam":
                with assert_raises():
                    b.load_index(BAM + ".bai")
            var offsets = List[VirtualOffset]()
            var names = List[String]()
            while True:
                offsets.append(b.tell())
                if case .some(row) = b.next_view():
                    names.append(String(row.qname()))
                else:
                    break
            for i in range(len(names) - 1, -1, -1):
                b.seek(offsets[i])
                assert_true(b.tell() == offsets[i])
                assert_equal(String(b.next_view().value().qname()), names[i])
                assert_true(b.tell() == offsets[i + 1])


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
