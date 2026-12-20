from blazeseq import SamReader, MemoryReader, AlignmentRecord, Alignment
from std.testing import assert_equal, assert_true, TestSuite

comptime HEADER = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\r\n"
comptime ROW = "read1\t99\tchr1\t1\t60\t4M\t=\t10\t-13\tACGT\t!+5I\tNM:i:1"
comptime MISSING = "*\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*"


def test_read() raises:
    var r = SamReader(MemoryReader(HEADER + ROW + "\n" + MISSING), capacity=3)
    assert_equal(len(r.header().lines), 2)
    assert_equal(r.header().reference_id("chr1").value(), 0)
    var row = r.next_view().value().copy()
    assert_equal(String(row.qname()), "read1")
    var saved = row.to_record()
    assert_true(r.next_view().value().flags().is_unmapped())
    assert_equal(String(saved.view().sequence()), "ACGT")


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()


def _primary[A: Alignment](ref row: A) raises -> Bool:
    assert_equal(row.sequence()[0], Byte(65))
    assert_equal(row.quality()[0], Byte(0))
    assert_equal(String(row.cigar()), "4M")
    return row.flags().is_primary() and not row.flags().is_unmapped()


def test_refills() raises:
    for size in range(1, 100):
        var reader = SamReader(
            MemoryReader(HEADER + ROW + "\r\n" + MISSING), capacity=size
        )
        assert_equal(reader.header().lengths[0], 1000)
        assert_true(not reader.header().reference_id("none"))
        var seen = 0
        for row in reader.views():
            if seen == 0:
                assert_true(_primary(row))
                assert_true(row.flags().is_paired())
                assert_equal(String(row.reference_name()), "chr1")
                assert_equal(String(row.mate_reference_name()), "chr1")
                assert_equal(row.position().value(), 0)
                assert_equal(row.mate_position().value(), 9)
                assert_equal(row.mapping_quality().value(), Byte(60))
                assert_equal(row.template_length(), -13)
                assert_equal(String(row.cigar()), "4M")
                assert_equal(row.sequence_length(), 4)
                assert_equal(String(row.quality()), "!+5I")
                assert_equal(row.phred(3), Byte(40))
                assert_equal(len(row.raw_tags()), 6)
            else:
                assert_true(not row.position())
                assert_true(not row.mate_position())
                assert_true(not row.mapping_quality())
                assert_equal(row.sequence_length(), 0)
                assert_equal(String(row.qname()), "")
                assert_equal(len(row.raw_tags()), 0)
            seen += 1
        assert_equal(seen, 2)
        assert_true(not reader.next_record())


def _retained() raises -> AlignmentRecord:
    var r = SamReader(MemoryReader(ROW))
    var result = r.next_record()
    return result.take()


def test_ownership() raises:
    var saved = _retained()
    assert_equal(String(saved.view().mate_reference_name()), "chr1")
    var r = SamReader(MemoryReader(MISSING + "\n" + ROW))
    assert_true(r.read_into(saved))
    assert_true(saved.view().flags().is_unmapped())
    assert_true(r.read_into(saved))
    assert_true(not r.read_into(saved))
    assert_equal(String(saved.view().sequence()), "ACGT")
    var rows = SamReader(MemoryReader(ROW + "\n" + ROW))
    var count = 0
    for rec in rows.records():
        assert_true(_primary(rec.view()))
        count += 1
    assert_equal(count, 2)


def test_late_error() raises:
    var input = HEADER + ROW + "\n"
    var r = SamReader(MemoryReader(input + "bad\n" + ROW), capacity=5)
    var saved = AlignmentRecord()
    assert_true(r.read_into(saved))
    for _ in range(2):
        try:
            _ = r.read_into(saved)
        except e:
            assert_equal(e.record_number, 2)
            assert_equal(String(saved.view().qname()), "read1")
            continue
        raise Error("Expected terminal failure")
    var reader = SamReader(MemoryReader(input + "bad"), capacity=3)
    _ = reader.next_view()
    try:
        _ = reader.next_view()
    except e:
        assert_equal(e.line_number, 4)
        assert_equal(e.file_position, Int64(input.byte_length()))
        return
    raise Error("Missing parse error")


def test_bad_row() raises:
    for line in [
        "r\t65536\t*\t0\t0\t*\t*\t0\t0\t*\t*",
        "r\t4\t*\t0\t256\t*\t*\t0\t0\t*\t*",
        "r\t4\t*\t0\t0\t*\t*\t0\t2147483648\t*\t*",
        "r\t4\t*\t0\t0\t*\t*\t0\t0\tAC\t!",
        "r\t4\t*\t0\t0\t1M\t*\t0\t0\tAC\t*",
        "r\t4\t*\t0\t0\t2Q\t*\t0\t0\tAC\t*",
        "r\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\tNM",
        "r\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\t",
    ]:
        var r = SamReader(MemoryReader(line))
        try:
            _ = r.next_view()
        except e:
            assert_equal(e.record_number, 1)
            continue
        raise Error("Accepted invalid SAM")


def test_headers() raises:
    for input in ["", HEADER, "@CO\ttest"]:
        var r = SamReader(MemoryReader(input))
        assert_true(not r.next_view())
    for bad in ["@SQ\tSN:r", "@SQ\tLN:21", "@SQ\tSN:r\tLN:0", HEADER + HEADER]:
        try:
            _ = SamReader(MemoryReader(bad))
        except:
            continue
        raise Error("Accepted invalid header")


def test_tags() raises:
    var text = String(ROW)
    for i in range(70):
        text += "\t" + String(chr(97 + i // 10)) + String(i % 10) + ":i:1"
    var r = SamReader(MemoryReader(text), capacity=5)
    var row = r.next_view().value()
    assert_equal(len(row.raw_tags()), 6 + 70 * 7)
