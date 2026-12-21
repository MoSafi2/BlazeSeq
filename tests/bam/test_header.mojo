"""Structured access to SAM header text and BAM dictionaries."""

from blazeseq import AlignmentHeader, BamReader, MemoryReader, SamReader
from test_boundaries import header, member
from std.testing import TestSuite, assert_equal, assert_raises, assert_true

comptime TEXT = (
    "@HD\tSO:coordinate\tVN:1.6\r\n"
    "@RG\tSM:sample one\tID:shared\tLB:lib:1\tPG:next\n"
    "@CO\tfirst\tID:free form\n"
    "@SQ\tLN:100\tSN:r\tUR:file:ref.fa\tx1:value\n"
    "@PG\tPN:mapper\tID:shared\tVN:2.1\n"
    "@PG\tID:next\tPP:shared\tCL:tool --arg a:b\n"
    "@CO\n"
    "@CO\tcafé\n"
)


def check(ref h: AlignmentHeader) raises:
    var info = h.info().value()
    assert_equal(String(info.get("VN").value()), "1.6")
    assert_equal(String(info.get("SO").value()), "coordinate")
    assert_true(not info.get("so"))
    assert_true(not info.comment())
    var group = h.read_group("shared").value()
    assert_equal(String(group.kind()), "@RG")
    assert_equal(String(group.get("SM").value()), "sample one")
    assert_equal(String(group.get("LB").value()), "lib:1")
    var last = h.program(String(group.get("PG").value())).value()
    assert_equal(String(last.get("CL").value()), "tool --arg a:b")
    var first = h.program(String(last.get("PP").value())).value()
    assert_equal(String(first.get("PN").value()), "mapper")
    assert_true(not first.get("PP"))
    assert_true(not h.read_group("SHARED"))
    assert_true(not h.program("absent"))
    var id = h.reference_id("r").value()
    var ref_info = h.reference(id).value()
    assert_equal(ref_info.id, 0)
    assert_equal(String(ref_info.name), "r")
    assert_equal(ref_info.length, 100)
    var sq = h.sequence(id).value()
    assert_equal(String(sq.get("UR").value()), "file:ref.fa")
    assert_equal(String(sq.get("x1").value()), "value")
    for invalid in [-1, 1]:
        assert_true(not h.reference(invalid))
        assert_true(not h.sequence(invalid))
    for key in ["", "V", "BAD", "1A", "A:"]:
        with assert_raises(contains="field name"):
            _ = sq.get(key)
    var kinds = String()
    var comments = List[String]()
    var fields = String()
    for entry in h.records():
        kinds += String(entry.kind())
        if case .some(comment) = entry.comment():
            comments.append(String(comment))
            assert_true(not entry.get("ID"))
        for field in entry:
            fields += String(field.name())
            assert_equal(
                String(field.value()), String(entry.get(field.name()).value())
            )
    assert_equal(kinds, "@HD@RG@CO@SQ@PG@PG@CO@CO")
    assert_equal(fields, "SOVNSMIDLBPGLNSNURx1PNIDVNIDPPCL")
    assert_equal(len(comments), 3)
    assert_equal(comments[0], "first\tID:free form")
    assert_equal(comments[1], "")
    assert_equal(comments[2], "café")


def test_both_formats() raises:
    var sam = SamReader(
        MemoryReader(TEXT + "q\t0\tr\t1\t60\t1M\t*\t0\t0\tA\t!\tRG:Z:shared"),
        capacity=1,
    )
    check(sam.header())
    var row = sam.next_view().value()
    var group = (
        sam.header()
        .read_group(String(row.tag("RG").value().as_string()))
        .value()
    )
    assert_equal(String(group.get("SM").value()), "sample one")
    assert_equal(
        sam.header().reference(row.reference_id().value()).value().length, 100
    )
    var bam = BamReader(MemoryReader(member(header(TEXT, 1))), capacity=1)
    check(bam.header())


def test_binary_only_dictionary() raises:
    var bam = BamReader(MemoryReader(member(header("@CO\tno SQ\n", 1))))
    assert_true(not bam.header().info())
    assert_true(not bam.header().sequence(0))
    assert_equal(bam.header().reference_id("r").value(), 0)
    assert_equal(String(bam.header().reference(0).value().name), "r")
    assert_equal(bam.header().reference(0).value().length, 100)
    assert_equal(len(bam.header().lines), 1)


def test_empty_header() raises:
    var empty = AlignmentHeader()
    assert_true(not empty.info())
    assert_true(not empty.sequence(0))
    assert_true(not empty.reference(0))
    assert_true(not empty.program("missing"))
    assert_true(not empty.read_group("missing"))
    for _ in empty.records():
        raise Error("Unexpected record")


def test_invalid_utf8_is_local() raises:
    var text = String("@RG\tID:one\tSM:x\n@CO\tx\n")
    var data = header(text)
    # Corrupt only the two placeholder values in the text section.
    for i in range(8, 8 + text.byte_length()):
        if data[i] == 120:  # x
            data[i] = 255
    var bam = BamReader(MemoryReader(member(data)))
    var group = bam.header().read_group("one").value()
    assert_equal(String(group.get("ID").value()), "one")
    with assert_raises():
        _ = group.get("SM")
    for entry in bam.header().records():
        if entry.kind() == "@CO":
            with assert_raises():
                _ = entry.comment()


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
