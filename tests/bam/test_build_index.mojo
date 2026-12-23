"""In-memory BAI/CSI construction and indexed reads over BGZF boundaries."""

from blazeseq.alignment import BAM
from blazeseq.alignment.cursor import _QuerySource
from blazeseq import (
    BamReader,
    SamReader,
    BgzfReader,
    Index,
    IndexBuilder,
    Region,
    IndexFormat,
    MemoryReader,
    VirtualOffset,
    AlignmentRecord,
    DecodedAlignment,
)
from std.testing import TestSuite, assert_equal, assert_raises, assert_true
from blazeseq.io import Reader, ByteSink
from test_boundaries import body, frame, header, member, put

comptime SAMPLE = "tests/test_data/alignment/indexed.bam"
comptime HD = "@HD\tVN:1.6\tSO:coordinate\n"
comptime LIMIT = 1 << 29


def _header(length: Int) -> List[Byte]:
    var data = header(HD, 2)
    data[len(data) - 6] = 115  # second reference is s
    for i in range(4):
        data[len(data) - 4 + i] = Byte((length >> (8 * i)) & 255)
    return data^


def _row(id: Int, pos: Int, unmapped: Bool = False) -> List[Byte]:
    var data = body()
    for i in range(4):
        data[i] = Byte((id >> (8 * i)) & 255)
        data[4 + i] = Byte((pos >> (8 * i)) & 255)
    if not unmapped:
        data[14] = 0
        data[12] = 1
        put(data, 16)  # 1M with missing SEQ
    return frame(data)


def _scan[R: Reader](mut r: BamReader[BgzfReader[R]]) raises -> Index:
    var builder = IndexBuilder(r.header(), format=.auto)
    var start = r.tell()
    while case .some(row) = r.next_view():
        var end = r.tell()
        builder.add(row, start, end)
        start = end
    return builder^.finish()


def test_build_from_path() raises:
    for workers in [1, 4]:
        var reader = BamReader(SAMPLE, capacity=1, workers=workers)
        _ = reader.next_view()
        var saved = reader.tell()
        var idx = Index.build(SAMPLE)
        assert_true(reader.tell() == saved)
        assert_equal(String(reader.next_view().value().qname()), "two")
        assert_true(idx.format() == IndexFormat.bai)
        assert_equal(len(idx), 2)
        assert_equal(idx.unplaced_count().value(), UInt64(1))
        var disk = Index(SAMPLE + ".bai")
        for id in range(2):
            var a = idx.metadata(id).value()
            var b = disk.metadata(id).value()
            assert_equal(a.mapped, b.mapped)
            assert_equal(a.unmapped, b.unmapped)
            assert_true(a.start == b.start and a.end == b.end)
        for pos, expected in [
            (0, "one"),
            (4, "onetwo"),
            (5, ""),
            (16384, "skip"),
            (20010, "skip"),
            (20011, ""),
            (30002, "del"),
            (39999, "ins"),
            (49999, "placed"),
        ]:
            var names = String()
            for row in reader.query(idx, "chr1", pos, pos + 1):
                names += String(row.qname())
            assert_equal(names, expected)
        var tail = reader.query_unmapped(idx)
        assert_equal(String(tail.next_view().value().qname()), "tail")
        assert_true(not tail.next_view())


def test_build_reader() raises:
    for mode in [IndexFormat.auto, IndexFormat.bai, IndexFormat.csi]:
        var reader = BamReader(SAMPLE)
        var start = reader.tell()
        assert_true(Bool(reader.next_view()))
        with assert_raises(contains="first alignment"):
            _ = Index.build(reader, format=mode)
        reader.seek(start)
        var index = Index.build(reader, format=mode)
        assert_equal(index.is_csi(), mode == IndexFormat.csi)
        assert_true(not reader.next_view())
        var hits = reader.query(index, "chr1", 0, 5)
        assert_equal(String(hits.next_view().value().qname()), "one")


def test_unterminated_sam_row_before_eof_markers() raises:
    var text = String(
        HD, "@SQ\tSN:r\tLN:100\nx\t0\tr\t1\t60\t1M\t*\t0\t0\tA\t*"
    )
    var stream = member(List(text.as_bytes()))
    stream.extend(member(List[Byte]()))
    stream.extend(member(List[Byte]()))
    for workers in [1, 4]:
        var reader = SamReader(
            BgzfReader(MemoryReader(stream.copy()), workers=workers), capacity=1
        )
        var idx = Index.build(reader)
        var plan = idx.plan(reader.header(), Region("r", 0, 1))
        plan._chunks[0].end = VirtualOffset(0, text.byte_length()).packed
        var hits = reader.execute(plan)
        assert_equal(String(hits.next_view().value().qname()), "x")
        assert_true(not hits.next_view())
        plan._chunks[0].end -= 1
        var bad = reader.execute(plan)
        with assert_raises(contains="inside"):
            _ = bad.next_view()


def test_match_error_preserves_owner_and_stops_cursor() raises:
    var data = _header(100)
    data.extend(_row(0, 0))
    var second = len(data)
    data.extend(_row(0, 1))
    data.extend(_row(0, 2))
    var original = BamReader(MemoryReader(member(data)))
    var idx = Index.build(original)
    # Keep every boundary valid but corrupt the second row's reference ID.
    data[second + 4] = 2
    var reader = BamReader(MemoryReader(member(data)), workers=4)
    var hits = reader.query(idx, "r", 0, 3)
    var saved = AlignmentRecord[BAM]()
    assert_true(hits.read_into(saved))
    with assert_raises(contains="reference ID"):
        _ = hits.read_into(saved)
    assert_equal(saved.position().value(), 0)
    with assert_raises(contains="earlier failure"):
        _ = hits.next_view()


def _check_boundaries[R: _QuerySource](
    mut reader: R, header_size: Int, second: VirtualOffset
) raises:
    var first = reader.tell()
    var alias = VirtualOffset(0, header_size)
    with assert_raises(contains="header"):
        reader.seek(VirtualOffset(0, header_size - 1))
    reader.seek(alias)
    assert_true(reader.tell() == first)
    var builder = IndexBuilder(reader.header())
    builder.add(reader.next_view().value(), alias, second)
    var row = reader.next_view().value()
    builder.add(row, second, reader.tell())
    var idx = builder^.finish()
    var hits = reader.query(idx, "s", 0, 1)
    assert_equal(hits.next_view().value().position().value(), 0)
    assert_true(not hits.next_view())
    assert_true(reader.tell() == second)


def test_header_alias_and_empty_members_before_chunk_end() raises:
    var h = _header(50000)
    var text = String(HD, "@SQ\tSN:s\tLN:50000\n")
    var first = String("a\t0\ts\t1\t60\t1M\t*\t0\t0\tA\t*\n")
    var second = String("b\t0\ts\t20000\t60\t1M\t*\t0\t0\tC\t*\n")
    for workers in [1, 3]:
        for count in range(3):
            var bam = member(h)
            bam.extend(member(_row(1, 0)))
            var sam = member(List(text.as_bytes()))
            sam.extend(member(List(first.as_bytes())))
            for _ in range(count):
                bam.extend(member(List[Byte]()))
                sam.extend(member(List[Byte]()))
            var b = VirtualOffset(len(bam), 0)
            var s = VirtualOffset(len(sam), 0)
            # Separate bins ensure the first query has a finite chunk end.
            bam.extend(member(_row(1, 19999)))
            sam.extend(member(List(second.as_bytes())))
            var br = BamReader(MemoryReader(bam^), workers=workers)
            var sr = SamReader(BgzfReader(MemoryReader(sam^), workers=workers))
            _check_boundaries(br, len(h), b)
            _check_boundaries(sr, text.byte_length(), s)


def test_member_end_chunk() raises:
    var data = _header(100)
    data.extend(_row(0, 0))
    var stream = member(data)
    stream.extend(member(List[Byte]()))
    var reader = BamReader(MemoryReader(stream^), workers=2)
    var idx = Index.build(reader)
    var plan = idx.plan(reader.header(), Region("r", 0, 1))
    plan._chunks[0].end = VirtualOffset(0, len(data)).packed
    var hits = reader.execute(plan)
    assert_true(hits.next_view())
    assert_true(not hits.next_view())
    plan._chunks[0].end -= 1
    var bad = reader.execute(plan)
    with assert_raises(contains="inside"):
        _ = bad.next_decoded()


def test_boundary() raises:
    for length in [LIMIT - 1, LIMIT, LIMIT + 1, 2147483647]:
        var data = _header(length)
        var first = _row(1, length - 1)
        data.extend(first[:9])
        var stream = member(data)
        stream.extend(member(List(first[9:])))
        stream.extend(member(List[Byte]()))
        var reader = BamReader(MemoryReader(stream^), capacity=1, workers=2)
        if length > LIMIT:
            with assert_raises(contains="BAI"):
                _ = Index.build(reader, format=.bai)
        var idx = _scan(reader)
        assert_equal(idx.is_csi(), length > LIMIT)
        assert_true(not idx.metadata(0))
        assert_equal(idx.metadata(1).value().mapped, UInt64(1))
        assert_equal(idx.unplaced_count().value(), UInt64(0))
        var before = reader.query(idx, "s", length - 2, length - 1)
        assert_true(not before.next_view())
        var q = reader.query(idx, "s", length - 1, length)
        assert_equal(q.next_view().value().position().value(), length - 1)
        assert_true(not q.next_view())
        var tail = reader.query_unmapped(idx)
        assert_true(not tail.next_view())


def test_empty_and_unplaced() raises:
    for count in [0, 2]:
        var data = _header(100)
        for _ in range(count):
            data.extend(_row(-1, -1, True))
        var r = BamReader(MemoryReader(member(data)))
        var idx = _scan(r)
        assert_equal(len(idx), 2)
        assert_true(not idx.metadata(0) and not idx.metadata(1))
        assert_equal(idx.unplaced_count().value(), UInt64(count))
        var empty = r.query(idx, "s", 0, 100)
        assert_true(not empty.next_view())
        var found = 0
        for row in r.query_unmapped(idx):
            assert_true(row.flags().is_unmapped())
            found += 1
        assert_equal(found, count)


def test_ties_and_reference_order() raises:
    var data = _header(100)
    data.extend(_row(0, 4))
    data.extend(_row(0, 4, True))
    data.extend(_row(1, 0))
    var r = BamReader(MemoryReader(member(data)))
    var idx = _scan(r)
    assert_equal(idx.metadata(0).value().mapped, UInt64(1))
    assert_equal(idx.metadata(0).value().unmapped, UInt64(1))
    assert_equal(idx.metadata(1).value().mapped, UInt64(1))
    var q = r.query(idx, "r", 4, 5)
    assert_true(not q.next_view().value().flags().is_unmapped())
    assert_true(q.next_view().value().flags().is_unmapped())
    assert_true(not q.next_view())


def test_reject_invalid() raises:
    for text in ["", "@HD\tVN:1.6\n", "@HD\tVN:1.6\tSO:queryname\n"]:
        var r = BamReader(MemoryReader(member(header(text))))
        with assert_raises(contains="SO:coordinate"):
            _ = _scan(r)
    for id, pos, reason in [
        (1, 3, "order"),
        (0, 7, "order"),
        (-1, 3, "coordinates"),
        (1, -1, "coordinates"),
        (-1, -1, "coordinates"),
        (1, LIMIT, "range"),
    ]:
        var data = _header(100)
        data.extend(_row(1, 4))
        data.extend(_row(id, pos))
        var r = BamReader(MemoryReader(member(data)))
        with assert_raises(contains=reason):
            _ = _scan(r)
    var data = _header(100)
    data.extend(_row(-1, -1, True))
    data.extend(_row(0, 0))
    var r = BamReader(MemoryReader(member(data)))
    with assert_raises(contains="tail"):
        _ = _scan(r)


def test_truncated() raises:
    var data = _header(100)
    data.extend(_row(0, 1))
    put(data, 44)
    var r = BamReader(MemoryReader(member(data)))
    with assert_raises(contains="Truncated"):
        _ = _scan(r)
    with assert_raises(contains="earlier failure"):
        _ = r.next_view()


@fieldwise_init
struct _ForwardOnly(Reader):
    # BGZF can track virtual offsets even when this reader cannot seek.
    var source: MemoryReader
    comptime requires_init = False

    def read_into(mut self, mut dst: Some[ByteSink]) raises:
        self.source.read_into(dst)

    def exhausted(self) -> Bool:
        return self.source.exhausted()


def test_forward_only() raises:
    var f = open(SAMPLE, "r")
    var r = BamReader(_ForwardOnly(MemoryReader(f.read_bytes())), capacity=1)
    var builder = IndexBuilder(r.header())
    var encoded = AlignmentRecord[BAM]()
    var decoded = DecodedAlignment()
    var start = r.tell()
    assert_true(r.read_into(encoded))
    builder.add(encoded, start, r.tell())
    start = r.tell()
    assert_true(r.read_into(decoded))
    builder.add(decoded, start, r.tell())
    start = r.tell()
    while case .some(row) = r.next_view():
        var end = r.tell()
        builder.add(row, start, end)
        start = end
    var index = builder^.finish()
    assert_equal(index.metadata(0).value().mapped, UInt64(5))
    assert_equal(index.unplaced_count().value(), UInt64(1))
    var other = BamReader(SAMPLE)
    var hits = other.query(index, "chr1", 0, 5)
    assert_equal(String(hits.next_view().value().qname()), "one")
    assert_equal(String(hits.next_view().value().qname()), "two")
    assert_true(not hits.next_view())


def test_offset_validation() raises:
    var r = BamReader(SAMPLE)
    var row = r.next_record()
    for start, end in [(10, 10), (11, 10), (9, 20), (12, 20)]:
        var builder = IndexBuilder(r.header())
        builder.add(row.value(), VirtualOffset(1), VirtualOffset(10))
        with assert_raises(contains="offsets"):
            builder.add(
                row.value(),
                VirtualOffset(UInt64(start)),
                VirtualOffset(UInt64(end)),
            )
        with assert_raises(contains="failed"):
            _ = builder^.finish()


def test_parallel_query_to_decoded_batches() raises:
    var data = member(header(HD, 1))
    var block = List[Byte]()
    var row = _row(0, 1)
    for _ in range(1000):
        block.extend(Span(row))
    var compressed = member(block)
    for _ in range(7):
        data.extend(Span(compressed))
    data.extend(member(_row(-1, -1, True)))
    var r = BamReader(MemoryReader(data^), workers=4)
    var idx = _scan(r)
    var hits = r.query(idx, "r", 1, 2)
    assert_true(Bool(hits.next_view()))
    var total = 0
    for batch in r^.batches[decoded=True](max_records=127):
        total += len(batch)
    assert_equal(total, 7000)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
