"""Streaming SAM/BAM columns, operation boundaries and indexed clipping."""

from blazeseq import (
    DecodedAlignment,
    BamReader,
    Index,
    MemoryReader,
    Region,
    SamReader,
)
from std.testing import TestSuite, assert_equal, assert_raises, assert_true

comptime ROOT = "tests/test_data/alignment/"
comptime HD = "@HD\tVN:1.6\n@SQ\tSN:r\tLN:1000\n@SQ\tSN:s\tLN:1000\n"


def test_operations() raises:
    var r = SamReader(
        MemoryReader(
            HD
            + "q\t16\tr\t11\t60\t1H2S1=1I1P1I1X1D2D1N1M1I\t*\t0\t0\tAACGGTTG\t!\"#$%&'(\n"
        ),
        capacity=1,
    )
    var p = r^.pileup()
    var kinds = String()
    var count = 0
    var expected = [2, 5, -1, -1, -1, -1, 6]
    var indels = [2, -3, 0, 0, 0, 0, 1]
    while case .some(col) = p.next_column():
        assert_equal(col.reference_id, 0)
        assert_equal(col.position, 10 + count)
        assert_equal(len(col), 1)
        for e in col:
            kinds.write(e.kind())
            assert_equal(e.is_head(), count == 0)
            assert_equal(e.is_tail(), count == 6)
            assert_equal(e.is_deletion(), 2 <= count and count <= 4)
            assert_equal(e.is_refskip(), count == 5)
            assert_true(e.record().flags().is_reverse())
            assert_equal(e.query_position().or_else(-1), expected[count])
            assert_equal(e.indel(), indels[count])
            if indels[count] > 0:
                assert_equal(e.insertion_start().value(), expected[count] + 1)
            else:
                assert_true(not e.insertion_start())
            if expected[count] < 0:
                assert_true(not e.base() and not e.quality())
            else:
                assert_equal(e.base().value(), Byte(67 if count == 0 else 84))
                assert_equal(e.quality().value(), Byte(expected[count]))
        count += 1
    assert_equal(kinds, "=XDDDNM")
    assert_true(not p.next_column())


def test_order_and_reuse() raises:
    var r = SamReader(
        MemoryReader(
            HD
            + "a\t0\tr\t1\t1\t1M\t*\t0\t0\tA\t*\n"
            "b\t256\tr\t1\t1\t3M\t*\t0\t0\t*\t*\n"
            "c\t1024\tr\t2\t1\t2M\t*\t0\t0\tGG\t*\n"
            "d\t2048\tr\t3\t1\t1M\t*\t0\t0\tC\t*\n"
            "e\t0\tr\t4\t1\t1I\t*\t0\t0\tA\t*\n"
            "f\t4\tr\t5\t1\t1M\t*\t0\t0\tA\t*\n"
            "g\t0\ts\t1\t1\t1M\t*\t0\t0\tT\t*\n"
            "u\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\n"
        ),
        capacity=1,
    )
    var p = r^.pileup()
    var result = String()
    while case .some(col) = p.next_column():
        result.write(t"{col.reference_id}/{col.position}")
        for e in col:
            result.write(e.record().qname())
            assert_true(not e.quality())
            assert_true(Bool(e.query_position()))
            assert_equal(Bool(e.base()), String(e.record().qname()) != "b")
    assert_equal(result, "0/0ab0/1bc0/2bcd1/0g")


def test_sorted_and_checked() raises:
    for text in [
        "a\t0\tr\t2\t1\t1M\t*\t0\t0\tA\t*\nb\t0\tr\t1\t1\t1M\t*\t0\t0\tG\t*",
        "a\t0\ts\t1\t1\t1M\t*\t0\t0\tA\t*\nb\t0\tr\t1\t1\t1M\t*\t0\t0\tG\t*",
    ]:
        var r = SamReader(MemoryReader(String(HD, text)))
        var p = r^.pileup()
        with assert_raises(contains="coordinate sorted"):
            _ = p.next_column()
    var broken = SamReader(
        MemoryReader(HD + "a\t0\tr\t1\t1\t1M\t*\t0\t0\tA\t*\nbad\n")
    )
    var bad = broken^.pileup()
    with assert_raises():
        _ = bad.next_column()
    with assert_raises(contains="Cannot resume"):
        _ = bad.next_column()
    var empty = SamReader(MemoryReader(HD))
    var p = empty^.pileup()
    assert_true(not p.next_column())
    var missing = SamReader(MemoryReader("a\t0\tr\t1\t1\t1M\t*\t0\t0\tA\t*"))
    var m = missing^.pileup()
    with assert_raises(contains="dictionary"):
        _ = m.next_column()


def test_indexed() raises:
    var regions: List[Region] = [
        Region("chr2", 99, 100),
        Region("chr1", 3, 4),
        Region("chr1", 3, 5),
        Region("chr1", 10, 11),
        Region("chr1", 20009, 20011),
        Region("chr1", 30001, 30002),
        Region("chr1", 39999, 40000),
    ]
    var b = BamReader(ROOT + "indexed.bam", capacity=1)
    var bi = Index(ROOT + "indexed.bam.bai")
    var q = b.query_many(bi, regions)
    var p = q^.pileup()
    var result = String()
    while case .some(col) = p.next_column():
        result.write(t"{col.reference_id}/{col.position}")
        for e in col:
            result.write(e.kind())
    assert_equal(result, "0/3MM0/4MM0/10N0/20009N0/20010M0/30001D1/99M")
    var s = SamReader.open_bgzf(ROOT + "indexed.sam.bgz", capacity=1)
    var si = Index(ROOT + "indexed.sam.bgz.csi")
    var plan = si.plan(s.header(), regions)
    var hits = s.execute(plan)
    var columns = hits^.pileup()
    var text = String()
    while case .some(col) = columns.next_column():
        text.write(t"{col.reference_id}/{col.position}")
        for e in col:
            text.write(e.kind())
    assert_equal(text, result)


def test_depth_and_ties() raises:
    # Exceed the usual 8,000 read limit without dropping any records.
    var text = String(HD)
    for i in range(8200):
        text.write(t"{i}\t0\tr\t1\t1\t1M\t*\t0\t0\tA\t!\n")
    var p = SamReader(MemoryReader(text)).pileup()
    var col = p.next_column().value()
    assert_equal(len(col), 8200)
    var i = 0
    for entry in col:
        assert_equal(String(entry.record().qname()), String(i))
        i += 1
    assert_equal(i, 8200)
    assert_true(not p.next_column())


def test_insertion_after_gap() raises:
    var p = SamReader(
        MemoryReader(HD + "q\t0\tr\t1\t1\t2D1I1M\t*\t0\t0\tGT\t!#")
    ).pileup()
    _ = p.next_column()
    for entry in p.next_column().value():
        assert_true(entry.is_deletion() and not entry.query_position())
        assert_equal(entry.insertion_start().value(), 0)
        assert_equal(entry.record().sequence()[0], Byte(71))
    for entry in p.next_column().value():
        assert_equal(entry.query_position().value(), 1)
        assert_equal(entry.quality().value(), Byte(2))


def test_long_cigar() raises:
    var b = BamReader(ROOT + "long.bam", capacity=1)
    var p = b^.pileup()
    var count = 0
    while case .some(col) = p.next_column():
        for e in col:
            assert_equal(e.query_position().value(), 2 * count)
            assert_equal(e.indel(), 1)
        count += 1
    assert_equal(count, 32768)


def test_repeat_column_and_tag_iteration() raises:
    var input = HD + "q\t0\tr\t1\t60\t1M\t*\t0\t0\tA\t!\tNM:i:1\tZZ:Z:test\n"
    var source = SamReader(MemoryReader(input))
    var pileup = source^.pileup()
    var column = pileup.next_column().value()
    var reader = SamReader(MemoryReader(input))
    var encoded = reader.next_record()
    var tags = encoded.value().tags()
    var decoded = DecodedAlignment(encoded.value().view())
    var fields = decoded.tags()
    for _ in range(2):
        var names = String()
        for tag in tags:
            names.write(tag.name())
        assert_equal(names, "NMZZ")
        names = String()
        for field in fields:
            names.write(field.name())
        assert_equal(names, "NMZZ")
        var count = 0
        for _ in column:
            count += 1
        assert_equal(count, 1)
        assert_equal(len(column), 1)
        assert_equal(len(fields), 2)
        assert_equal(tags.get("NM").value().as_int(), 1)
        assert_equal(fields.get("NM").value().as_int(), 1)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
