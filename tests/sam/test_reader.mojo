from blazeseq.alignment import SAM
from blazeseq import (
    SamReader,
    MemoryReader,
    AlignmentRecord,
    Alignment,
    AlignmentFlags,
)
from blazeseq.CONSTS import simd_width
from std.testing import assert_equal, assert_true, assert_raises, TestSuite

comptime HEADER = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\r\n"
comptime ROW = "read1\t99\tchr1\t1\t60\t4M\t=\t10\t-13\tACGT\t!+5I\tNM:i:1"
comptime MISSING = "*\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*"


def test_reference_sentinels_without_dictionary() raises:
    for ref_name, mate in [
        ("=", "*"),
        ("*bad", "*"),
        ("r", "=bad"),
        ("r", "*bad"),
    ]:
        var row = String(
            "q\t0\t", ref_name, "\t1\t0\t*\t", mate, "\t0\t0\t*\t*"
        )
        var reader = SamReader(MemoryReader(row))
        with assert_raises(contains="reference name"):
            _ = reader.next_view()


def test_read() raises:
    var r = SamReader(MemoryReader(HEADER + ROW + "\n" + MISSING), capacity=3)
    assert_equal(r.header().line_count(), 2)
    assert_equal(r.header().reference_id("chr1").value(), 0)
    var row = r.next_view().value().copy()
    assert_equal(String(row.qname()), "read1")
    var saved = row.to_record()
    assert_true(r.next_view().value().flags().is_unmapped())
    assert_equal(String(saved.sequence()), "ACGT")


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()


def _primary[A: Alignment](ref row: A) raises -> Bool:
    assert_equal(row.sequence()[0], Byte(65))
    assert_equal(row.quality()[0], Byte(0))
    assert_equal(String(row.cigar().checked()), "4M")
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


def _retained() raises -> AlignmentRecord[SAM]:
    var r = SamReader(MemoryReader(ROW))
    var result = r.next_record()
    return result.take()


def test_ownership() raises:
    var saved = _retained()
    assert_equal(String(saved.mate_reference_name()), "chr1")
    var r = SamReader(MemoryReader(MISSING + "\n" + ROW))
    assert_true(r.read_into(saved))
    assert_true(saved.flags().is_unmapped())
    assert_true(r.read_into(saved))
    assert_true(not r.read_into(saved))
    assert_equal(String(saved.sequence()), "ACGT")
    var rows = SamReader(MemoryReader(ROW + "\n" + ROW))
    var count = 0
    for rec in rows.records():
        assert_true(_primary(rec))
        count += 1
    assert_equal(count, 2)


def test_late_error() raises:
    var input = HEADER + ROW + "\n"
    var r = SamReader(MemoryReader(input + "bad\n" + ROW), capacity=5)
    var saved = AlignmentRecord[SAM]()
    assert_true(r.read_into(saved))
    for _ in range(2):
        try:
            _ = r.read_into(saved)
        except e:
            assert_equal(e.record_number, 2)
            assert_equal(String(saved.qname()), "read1")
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
    assert_equal(row.tag("g9").value().as_int(), 1)


def test_dictionary_policy() raises:
    for row in [
        "x\t0\tother\t1\t30\t1M\t*\t0\t0\tA\t!",
        "x\t1\tchr1\t1\t30\t1M\tother\t1\t0\tA\t!",
    ]:
        var r = SamReader(MemoryReader(HEADER + ROW + "\n" + row), capacity=1)
        var saved = AlignmentRecord[SAM]()
        assert_true(r.has_more())
        assert_true(r.read_into(saved))
        with assert_raises(contains="Unknown SAM reference"):
            _ = r.read_into(saved)
        assert_true(not r.has_more())
        assert_equal(saved.reference_id().value(), 0)
        assert_equal(saved.mate_reference_id().value(), 0)
        assert_equal(String(saved.qname()), "read1")
    var permissive = SamReader(MemoryReader(ROW))
    var named = permissive.next_view().value()
    assert_true(not named.reference_id())
    assert_equal(String(named.reference_name()), "chr1")
    var strict = SamReader(MemoryReader(ROW), require_dictionary=True)
    with assert_raises(contains="Unknown SAM reference"):
        _ = strict.next_record()
    var unmapped = SamReader(MemoryReader(MISSING), require_dictionary=True)
    assert_true(not unmapped.next_view().value().reference_id())
    assert_true(not unmapped.next_view())
    assert_true(not unmapped.has_more())


def test_header_metadata() raises:
    var r = SamReader(
        MemoryReader(
            HEADER + "@RG\tSM:x\tID:one\n@PG\tID:one\n@CO\ttest\tmessage"
        )
    )
    assert_equal(r.header().read_groups["one"], 2)
    assert_equal(r.header().programs["one"], 3)
    for bad in [
        "@RG\tSM:x",
        "@PG\tPN:x",
        "@RG\tID:x\n@RG\tID:x",
        "@PG\tID:x\tID:y",
        "@ZZ\tID:x",
        "@HD\tSO:unknown",
        "@HD\tVN:bogus",
        "@HD\tVN:1.",
        "@HD\tVN:1.6.1",
        "@CO\tx\n@HD\tVN:1.6",
    ]:
        with assert_raises():
            _ = SamReader(MemoryReader(bad))


def test_auxiliary_values() raises:
    for tag in [
        "NM:i:2",
        "xx:i:4294967296",
        "xx:i:-2147483649",
        "xx:i:+",
        "xx:i:bad",
        "xx:H:0",
        "xx:H:AFGG",
        "xx:A:ab",
        "xx:A:",
        "xx:f:.",
        "xx:f:1e",
        "xx:B:C,256",
        "xx:B:c,-129",
        "xx:B:I,-1",
        "xx:B:f,1.2,",
        "xx:B:s,32768",
        "xx:B:i,2147483648",
        "xx:B:A,1",
        "xx:B:",
    ]:
        var text = HEADER + ROW + "\t" + tag
        var r = SamReader(MemoryReader(text), capacity=3)
        with assert_raises():
            _ = r.next_decoded()
        assert_true(not r.has_more())
        var ordinary = SamReader(MemoryReader(text), capacity=3)
        with assert_raises():
            ordinary.next_view().value().validate()
    var valid = (
        ROW
        + "\tXA:A:a\tXb:H:ABCD\tX0:B:I,0,4294967295\tZ9:Z:\ta0:i:-2147483648\tz9:B:f,-1.2e+3,0\tZZ:B:C"
    )
    var r = SamReader(MemoryReader(valid), capacity=1)
    assert_true(Bool(r.next_view()))


def test_auxiliary_ascii_boundaries() raises:
    for size in [0, simd_width - 1, simd_width, simd_width + 1, 2 * simd_width]:
        var value = String(" ") * size
        var prefix = ROW + "\tZZ:Z:" + value
        var r = SamReader(MemoryReader(prefix + "\tXI:i:1"), capacity=1)
        var row = r.next_view().value()
        assert_equal(String(row.tag("ZZ").value().as_string()), value)
        for bad in ["\x01", "\x7f", "é"]:
            var data = prefix + bad + "\tXI:i:1"
            var invalid = SamReader(MemoryReader(data), capacity=1)
            with assert_raises(contains="Invalid SAM field byte"):
                _ = invalid.next_view()


def test_flag_predicates() raises:
    for bit in range(12):
        var f = AlignmentFlags(UInt16(1 << bit))
        assert_equal(f.is_paired(), bit == 0)
        assert_equal(f.is_proper_pair(), bit == 1)
        assert_equal(f.is_unmapped(), bit == 2)
        assert_equal(f.is_mate_unmapped(), bit == 3)
        assert_equal(f.is_reverse(), bit == 4)
        assert_equal(f.is_mate_reverse(), bit == 5)
        assert_equal(f.is_first_segment(), bit == 6)
        assert_equal(f.is_last_segment(), bit == 7)
        assert_equal(f.is_secondary(), bit == 8)
        assert_equal(f.is_qc_fail(), bit == 9)
        assert_equal(f.is_duplicate(), bit == 10)
        assert_equal(f.is_supplementary(), bit == 11)
        assert_equal(f.is_primary(), bit != 8 and bit != 11)
