from blazeseq import (
    SamReader,
    BamReader,
    AlignmentQueryPlan,
    Region,
    Index,
    VirtualOffset,
    MemoryReader,
)
from std.testing import TestSuite, assert_equal, assert_true, assert_raises

comptime ROOT = "tests/test_data/alignment/"
comptime BAM = ROOT + "indexed.bam"


def test_intervals() raises:
    for workers in [1, 4]:
        _intervals(workers)


def _intervals(workers: Int) raises:
    for suffix in [".bai", ".csi"]:
        var idx = Index(BAM + suffix)
        assert_equal(len(idx), 2)
        assert_equal(idx.is_csi(), suffix == ".csi")
        assert_equal(idx.unplaced_count().value(), UInt64(1))
        var b = BamReader(BAM, capacity=1, workers=workers)
        assert_equal(b.workers(), workers)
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
            for row in b.query(idx, "chr1", start, start + 1):
                names += String(row.qname())
            assert_equal(names, expected)
        var windows: List[Region] = [
            Region("chr2", 99, 100),
            Region("chr1", 3, 6),
            Region("chr1", 0, 5),
            Region("chr1", 0, 5),
        ]
        var q = b.query_many(idx, windows)
        var saved = q.next_record()
        assert_equal(String(q.next_view().value().qname()), "two")
        assert_equal(String(q.next_view().value().qname()), "other")
        assert_true(not q.next_view())
        assert_equal(String(saved.value().view().qname()), "one")
        var tail = b.query_unmapped(idx)
        assert_equal(String(tail.next_view().value().qname()), "tail")
        assert_true(not tail.next_view())
        var all_unmapped = b.query_unmapped(idx, include_placed=True)
        assert_equal(String(all_unmapped.next_view().value().qname()), "placed")
        assert_equal(String(all_unmapped.next_view().value().qname()), "tail")
        assert_true(not all_unmapped.next_view())


def test_metadata() raises:
    for suffix in [".bai", ".csi"]:
        var idx = Index(BAM + suffix)
        var a = idx.metadata(0).value()
        var b = idx.metadata(1).value()
        assert_equal(a.mapped, UInt64(5))
        assert_equal(a.unmapped, UInt64(1))
        assert_equal(b.mapped, UInt64(1))
        assert_equal(b.unmapped, UInt64(0))
        assert_equal(idx.unplaced_count().value(), UInt64(1))
        var reader = BamReader(BAM)
        reader.seek(a.start)
        assert_equal(String(reader.next_view().value().qname()), "one")
        assert_true(a.end == b.start)
        reader.seek(b.start)
        assert_equal(String(reader.next_view().value().qname()), "other")
        reader.seek(b.end)
        assert_equal(String(reader.next_view().value().qname()), "tail")
        with assert_raises():
            _ = idx.metadata(-1)
        with assert_raises():
            _ = idx.metadata(2)


def test_sam_and_index_together() raises:
    # Exercise gzip seekability and FileHandle.seek in the same program.
    var sam = SamReader(ROOT + "indexed.sam")
    var index = Index(BAM + ".bai")
    var mapped = List[UInt64](length=len(index), fill=0)
    var unmapped = List[UInt64](length=len(index), fill=0)
    var tail = UInt64(0)
    while case .some(row) = sam.next_view():
        if case .some(i) = row.reference_id():
            if row.flags().is_unmapped():
                unmapped[i] += 1
            else:
                mapped[i] += 1
        else:
            tail += 1
    for i in range(len(index)):
        var counts = index.metadata(i).value()
        assert_equal(counts.mapped, mapped[i])
        assert_equal(counts.unmapped, unmapped[i])
    assert_equal(tail, index.unplaced_count().value())


def test_optional_metadata() raises:
    # BAI with a single reference and no bins or linear windows.
    var empty = List[Byte](length=16, fill=0)
    empty[0] = 66
    empty[1] = 65
    empty[2] = 73
    empty[3] = 1
    empty[4] = 1
    var index = Index(Span(empty))
    assert_true(not index.metadata(0))
    assert_true(not index.unplaced_count())

    # One metadata pseudo-bin (37450), two 16-byte entries, no windows.
    var data = List[Byte](length=56, fill=0)
    for i in range(8):
        data[i] = empty[i]
    data[8] = 1
    data[12] = 0x4A
    data[13] = 0x92
    data[16] = 2
    data[43] = 0x80
    var counts = Index(Span(data))
    assert_equal(counts.metadata(0).value().mapped, UInt64(1) << 63)
    assert_equal(counts.metadata(0).value().unmapped, UInt64(0))
    with assert_raises(contains="Truncated"):
        _ = Index(Span(data)[:51])
    data[20] = 1
    with assert_raises(contains="Reversed"):
        _ = Index(Span(data))
    data[16] = 1
    with assert_raises(contains="metadata"):
        _ = Index(Span(data))


def test_chunk_ends_inside_row() raises:
    var reader = BamReader(BAM, workers=4)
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
    var b = BamReader(BAM)
    var idx = Index.discover(BAM)
    assert_true(idx.is_csi())
    var q = b.query(idx, "chr1", 0, 0)
    assert_true(not q.next_view())
    with assert_raises():
        _ = b.query(idx, "chr1", -1, 1)
    with assert_raises():
        _ = b.query(idx, "chr1", 2, 1)
    with assert_raises():
        _ = b.query(idx, "unknown", 0, 1)
    with assert_raises():
        _ = Index(BAM + ".bai", max_bytes=8)
    with assert_raises():
        _ = Index(BAM)
    with assert_raises():
        _ = Index(ROOT + "truncated.bam")
    with assert_raises():
        _ = VirtualOffset(0, 65536)
    with assert_raises():
        b.seek(VirtualOffset(0))
    with assert_raises():
        b.seek(VirtualOffset(999999, 0))
    var f = open(BAM, "r")
    var m = BamReader(MemoryReader(f.read_bytes()))
    with assert_raises():
        _ = Index.discover(ROOT + "unknown.bam")
    var first = m.query(idx, "chr1", 0, 1)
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
                    _ = b.query(Index(BAM + ".bai"), "chr1", 0, 1)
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


def _saved_plan() raises -> AlignmentQueryPlan:
    var reader = BamReader(BAM)
    var idx = Index.discover(BAM)
    var regions: List[Region] = [
        Region("chr2", 99, 100),
        Region("chr1", 4, 5),
        Region("chr1", 0, 4),
        Region("chr1", 0, 3),
        Region("chr1", 0, 4),
        Region("chr1", 100, 100),
        Region("chr1", 49999, 50000),
    ]
    return idx.plan(reader.header(), regions)


def test_reusable_plan() raises:
    var plan = _saved_plan()
    assert_equal(plan.interval_count(), 3)
    assert_true(plan.chunk_count() > 0)
    var a = BamReader(BAM, capacity=1)
    var b = BamReader(BAM, workers=2)
    var left = a.execute(plan)
    var right = b.execute(plan)
    for expected in ["one", "two", "placed", "other"]:
        assert_equal(String(left.next_view().value().qname()), expected)
        assert_equal(String(right.next_view().value().qname()), expected)
    assert_true(not left.next_view())
    assert_true(not right.next_view())
    var again = a.execute(plan)
    var names = String()
    for hit in again.views():
        names.write(hit.qname())
    assert_equal(names, "onetwoplacedother")
    var wrong = BamReader(ROOT + "edges.bam")
    with assert_raises(contains="count"):
        _ = wrong.execute(plan)


def test_independent_index() raises:
    var r = BamReader(BAM)
    var region = Region("chr1", 0, 5)
    var q = r.query(Index.build(BAM), region)
    assert_equal(String(q.next_view().value().qname()), "one")
    var index = Index.discover(BAM)
    var plan = index.plan(r.header(), region)
    var other = BamReader(BAM)
    var direct = r.query(index, region)
    var explicit = other.execute(plan)
    for name in ["one", "two"]:
        assert_equal(String(direct.next_view().value().qname()), name)
        assert_equal(String(explicit.next_view().value().qname()), name)
    var empty = index.plan(r.header(), Region("chr1", 5, 5))
    assert_equal(empty.chunk_count(), 0)
    var none = r.execute(empty)
    assert_true(not none.next_view())
    var tail = index.plan_unmapped()
    var hits = r.execute(tail)
    assert_equal(String(hits.next_view().value().qname()), "tail")
    assert_true(not hits.next_view())
    var all_unmapped = index.plan_unmapped(include_placed=True)
    var both = r.execute(all_unmapped)
    assert_equal(String(both.next_view().value().qname()), "placed")
    assert_equal(String(both.next_view().value().qname()), "tail")
    assert_true(not both.next_view())


def test_sparse_window_union() raises:
    # Include empty, adjacent, duplicate and out-of-order windows. Compare
    # both the normalized file ranges and ordered hits to independent scans.
    from blazeseq.alignment.query import _PlannedChunk, _merge

    for suffix in [".bai", ".csi"]:
        var reader = BamReader(BAM)
        var idx = Index(BAM + suffix)
        var regions: List[Region] = [
            Region("chr2", 99, 100),
            Region("chr1", 49999, 50000),
            Region("chr1", 2, 5),
            Region("chr1", 0, 2),
            Region("chr1", 30002, 30003),
            Region("chr1", 30002, 30003),
            Region("chr1", 8, 8),
        ]
        for i in range(250, 0, -1):
            regions.append(Region("chr1", i * 167, i * 167 + 1))
        var chunks = List[_PlannedChunk]()
        for region in regions:
            var single = idx.plan(reader.header(), region)
            chunks.extend(Span(single._chunks))
        _merge(chunks)
        var plan = idx.plan(reader.header(), regions)
        assert_equal(plan.chunk_count(), len(chunks))
        for i in range(len(chunks)):
            assert_equal(plan._chunks[i].start, chunks[i].start)
            assert_equal(plan._chunks[i].end, chunks[i].end)

        var expected = String()
        while case .some(row) = reader.next_view():
            var pos = row.start().or_else(-1)
            var end = row.overlap_end().or_else(-1)
            for region in regions:
                if (
                    region.name.as_string_slice() == row.reference_name()
                    and Int(region.bounds.start()) < Int(region.bounds.end())
                    and pos < Int(region.bounds.end())
                    and end > Int(region.bounds.start())
                ):
                    expected.write(t"{row.qname()} ")
                    break
        var hits = reader.execute(plan)
        var actual = String()
        while case .some(row) = hits.next_view():
            actual.write(t"{row.qname()} ")
        assert_equal(actual, expected)


def test_parent_bin_minimum_linear_bound() raises:
    # One BAI parent bin, one chunk [10, 90), two non-monotone bounds.
    var raw = List[Byte](length=56, fill=0)
    raw[0] = 66
    raw[1] = 65
    raw[2] = 73
    raw[3] = 1
    raw[4] = 1
    raw[8] = 1
    raw[16] = 1
    raw[20] = 10
    raw[28] = 90
    raw[36] = 2
    raw[40] = 60
    raw[48] = 20
    var index = Index(Span(raw))
    var sam = SamReader(MemoryReader("@SQ\tSN:r\tLN:100000\n"))
    var regions: List[Region] = [Region("r", 1, 2), Region("r", 17000, 17001)]
    var plan = index.plan(sam.header(), regions)
    assert_equal(plan.chunk_count(), 1)
    assert_equal(plan._chunks[0].start, UInt64(20))
    regions.append(Region("r", 35000, 35001))
    var missing = index.plan(sam.header(), regions)
    assert_equal(missing._chunks[0].start, UInt64(10))


def test_window_regression() raises:
    var r = BamReader(BAM)
    var idx = Index.discover(BAM)
    var regions: List[Region] = [
        Region("chr1", 0, 1),
        Region("chr1", 3, 4),
        Region("chr1", 30000, 30001),
        Region("chr2", 99, 100),
    ]
    var plan = idx.plan(r.header(), regions)
    var first = r.next_record()
    var second = r.next_record()
    var window = 0
    while case .some(row) = r.next_view():
        _ = plan._matches(row, window)
    assert_equal(window, 3)
    assert_true(plan._matches(second.value(), window))
    assert_equal(window, 1)
    assert_true(plan._matches(first.value(), window))
    assert_equal(window, 0)


def test_shared_parent_bin_lower_bound() raises:
    from blazeseq.alignment.binning import _Bin
    from blazeseq.alignment.query import _Chunk

    var r = BamReader(BAM)
    var index = Index(BAM + ".bai")
    # Three disjoint windows share a parent bin. The last BAI lower
    # bound goes backwards and must restore the early part of its chunk.
    index._refs[0].bins = [_Bin(0, 0, 1)]
    index._refs[0].chunks = [_Chunk(10, 100)]
    index._refs[0].offsets = [40, 80, 20]
    var windows: List[Region] = [
        Region("chr1", 0, 1),
        Region("chr1", 16384, 16385),
        Region("chr1", 32768, 32769),
    ]
    var plan = index.plan(r.header(), windows)
    assert_equal(plan.chunk_count(), 1)
    assert_equal(plan._chunks[0].start, UInt64(20))
    assert_equal(plan._chunks[0].end, UInt64(100))


def test_many_windows_and_early_exit() raises:
    var regions = List[Region]()
    for i in range(1000):
        regions.append(Region("chr1", 10 + i * 20, 11 + i * 20))
    regions.append(Region("chr2", 99, 100))
    for suffix in [".bai", ".csi"]:
        var r = BamReader(BAM, workers=4)
        var plan = Index(BAM + suffix).plan(r.header(), regions)
        var query = r.execute(plan)
        assert_equal(String(query.next_view().value().qname()), "skip")
        assert_equal(String(r.next_view().value().qname()), "del")
        var again = r.execute(plan)
        assert_equal(String(again.next_view().value().qname()), "skip")
        assert_equal(String(again.next_view().value().qname()), "other")
        assert_true(not again.next_view())


def test_compact_index_layouts() raises:
    from std.sys import size_of
    from blazeseq.alignment.binning import _Bin
    from blazeseq.alignment.query import _Chunk, _PlannedChunk

    assert_equal(size_of[_Chunk](), 16)
    comptime if size_of[Int]() == 8:
        assert_equal(size_of[_Bin](), 24)
        assert_equal(size_of[_PlannedChunk](), 24)


def test_csi_sparse_bounds() raises:
    from test_boundaries import put

    # Depth two. Bin 2 starts at the same coordinate as leaf 17.
    # Write out of order so sorting must keep each loffset with its bin.
    var data: List[Byte] = [67, 83, 73, 1]
    for v in [14, 2, 0, 2, 6]:
        put(data, v)
    for number, loffset, start, end in [
        (2, 75, 80, 90),
        (11, 35, 40, 50),
        (0, 0, 10, 100),
        (10, 999, 0, 0),
        (18, 999, 90, 100),
        (9, 15, 20, 30),
    ]:
        put(data, number)
        put(data, loffset, 8)
        put(data, Int(end != 0))
        if end:
            put(data, start, 8)
            put(data, end, 8)
    put(data, 0)
    var idx = Index(Span(data))
    ref entry = idx._refs[0]
    assert_equal(len(entry.offsets), len(entry.bins))
    assert_equal(entry.csi_lower(9), UInt64(15))
    assert_equal(entry.csi_lower(10), UInt64(0))
    assert_equal(entry.csi_lower(15), UInt64(35))
    assert_equal(entry.csi_lower(17), UInt64(75))
    assert_equal(entry.csi_lower(18), UInt64(0))
    assert_equal(entry.upper(9), UInt64(40))
    assert_equal(entry.upper(16), UInt64(80))
    assert_equal(entry.upper(72), ~UInt64(0))
    var r = BamReader(BAM)
    var plan = idx.plan(r.header(), Region("chr1", 0, 16384))
    assert_equal(plan.chunk_count(), 1)
    assert_equal(plan._chunks[0].start, UInt64(15))
    assert_equal(plan._chunks[0].end, UInt64(40))


def test_chunk_expiration_and_resume() raises:
    from blazeseq.alignment.query import _PlannedChunk, _merge

    # A contained range can keep a larger merged chunk alive.
    var chunks: List[_PlannedChunk] = [
        _PlannedChunk(20, 30, 2),
        _PlannedChunk(10, 40, 0),
        _PlannedChunk(40, 50, 1),
    ]
    _merge(chunks)
    assert_equal(len(chunks), 1)
    assert_equal(chunks[0].last_window, 2)
    assert_equal(chunks[0].end, UInt64(50))

    var r = BamReader(BAM, workers=4)
    var idx = Index.build(BAM)
    var plan = idx.plan(r.header(), Region("chr1", 0, 1))
    # After "two" the window is exhausted. Neither the rest of this
    # range nor a subsequent expired range should advance the reader.
    var boundary = idx.metadata(1).value()
    plan._chunks[0].end = boundary.start.packed
    plan._chunks.append(
        _PlannedChunk(boundary.start.packed, boundary.end.packed, 0)
    )
    var hits = r.execute(plan)
    assert_equal(String(hits.next_view().value().qname()), "one")
    assert_true(not hits.next_view())
    assert_equal(String(r.next_view().value().qname()), "skip")


def test_same_leaf_keeps_last_window() raises:
    var regions: List[Region] = [
        Region("chr1", 0, 1),
        Region("chr1", 8, 9),
        Region("chr1", 100, 101),
    ]
    var r = BamReader(BAM)
    for suffix in [".bai", ".csi"]:
        var plan = Index(BAM + suffix).plan(r.header(), regions)
        var hits = r.execute(plan)
        assert_equal(String(hits.next_view().value().qname()), "one")
        assert_equal(String(hits.next_view().value().qname()), "skip")
        assert_true(not hits.next_view())


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
