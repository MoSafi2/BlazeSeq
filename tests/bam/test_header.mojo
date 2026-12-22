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
    assert_equal(String(from_utf8=h.raw_text()), TEXT)
    var info = h.info().value()
    assert_equal(String(info.get("VN").value()), "1.6")
    assert_equal(String(info.get("SO").value()), "coordinate")
    assert_true(not info.get("so"))
    assert_true(not info.comment())
    var group = h.read_group("shared").value()
    assert_equal(String(group.kind()), "@RG")
    assert_equal(String(group.get("SM").value()), "sample one")
    assert_equal(String(group.get("LB").value()), "lib:1")
    var last = h.program(group.get("PG").value()).value()
    assert_equal(String(last.get("CL").value()), "tool --arg a:b")
    var first = h.program(last.get("PP").value()).value()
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
        sam.header().read_group(row.tag("RG").value().as_string()).value()
    )
    assert_equal(String(group.get("SM").value()), "sample one")
    assert_equal(
        sam.header().reference(row.reference_id().value()).value().length, 100
    )
    var bam = BamReader(MemoryReader(member(header(TEXT, 1))), capacity=1)
    check(bam.header())


def test_raw_text() raises:
    for ending in ["", "\n", "\r\n", "\r"]:
        var text = String("@CO\tfirst\r\n@SQ\tLN:100\tSN:r\n@CO\tlast") + ending
        var sam = SamReader(MemoryReader(text.copy()), capacity=1)
        assert_equal(String(from_utf8=sam.header().raw_text()), text)
        assert_equal(String(from_utf8=sam.header().line(2)), "@CO\tlast")
        for i in [-1, 3]:
            with assert_raises(contains="line index"):
                _ = sam.header().line(i)
        var padded = text + "\x00\x00"
        var bam = BamReader(MemoryReader(member(header(padded, 1))), capacity=1)
        assert_equal(String(from_utf8=bam.header().raw_text()), padded)
        assert_equal(String(from_utf8=bam.header().line(2)), "@CO\tlast")
        assert_equal(bam.header().line_count(), 3)
        assert_equal(String(bam.header().reference(0).value().name), "r")
    var bare = SamReader(MemoryReader("q\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*"))
    assert_equal(len(bare.header().raw_text()), 0)
    assert_equal(String(bare.next_view().value().qname()), "q")


def test_header_padding_is_terminal() raises:
    for text in [
        "@CO\tfirst\x00@RG\tID:hidden\n",
        "@CO\tfirst\n\x00\x00@RG\tID:hidden\n",
    ]:
        with assert_raises(contains="padding"):
            _ = BamReader(MemoryReader(member(header(text))), capacity=1)


def test_reference_sentinels() raises:
    for marker in ["*", "="]:
        var text = String("@SQ\tSN:", marker, "\tLN:100\n")
        with assert_raises(contains="reference name"):
            _ = SamReader(MemoryReader(text))
        var binary = header("", 1)
        binary[16] = marker.as_bytes()[0]
        with assert_raises(contains="reference name"):
            _ = BamReader(MemoryReader(member(binary)))


def test_borrowed_lookup() raises:
    var text = String()
    var ids = Dict[String, Int]()
    for i in range(1024):
        var name = String("scaffold_with_a_long_shared_prefix_", i)
        ids[name] = i
        text.write("@SQ\tLN:100\tSN:", name, "\n")
    var sam = SamReader(MemoryReader(text.copy()), capacity=3)
    ref h = sam.header()
    assert_equal(h.reference_count(), len(ids))
    assert_equal(String(from_utf8=h.raw_text()), text)
    for entry in h.references():
        var name = entry.name
        assert_equal(
            h.reference_id(name).value(), ids.get(String(name)).value()
        )
        assert_equal(h.reference_id(name).value(), entry.id)
        assert_true(not h.reference_id(String(name, "X")))
        assert_true(not h.reference_id(name.upper()))
        # The numeric dictionary borrows the SN field in the original line.
        var sn = h.sequence(entry.id).value().get("SN").value()
        assert_true(sn.unsafe_ptr() == name.unsafe_ptr())


def test_binary_only_dictionary() raises:
    var bam = BamReader(MemoryReader(member(header("@CO\tno SQ\n", 1))))
    var only = BamReader(MemoryReader(member(header("", 1))))
    assert_equal(len(only.header().raw_text()), 0)
    assert_equal(String(from_utf8=bam.header().raw_text()), "@CO\tno SQ\n")
    assert_true(not only.header().is_empty())
    var it = only.header().references()
    assert_equal(String(it.__next__().name), "r")
    assert_true(not bam.header().info())
    assert_true(not bam.header().sequence(0))
    assert_equal(bam.header().reference_id("r").value(), 0)
    assert_equal(String(bam.header().reference(0).value().name), "r")
    assert_equal(bam.header().reference(0).value().length, 100)
    assert_equal(bam.header().line_count(), 1)


def test_empty_header() raises:
    var empty = AlignmentHeader()
    assert_true(empty.is_empty())
    assert_true(not empty.version())
    assert_equal(len(empty.comments()), 0)
    assert_equal(len(empty.program_leaves()), 0)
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
    assert_equal(bam.header().raw_text()[14], UInt8(255))
    var group = bam.header().read_group("one").value()
    assert_equal(String(group.get("ID").value()), "one")
    with assert_raises():
        _ = group.get("SM")
    with assert_raises():
        _ = bam.header().comments()
    for field in group:
        if field.name() == "SM":
            assert_equal(field.value_bytes()[0], Byte(255))
    for entry in bam.header().records():
        if entry.kind() == "@CO":
            assert_equal(entry.comment_bytes().value()[0], Byte(255))
            with assert_raises():
                _ = entry.comment()


def check_collections(ref h: AlignmentHeader) raises:
    assert_true(not h.is_empty())
    var version = h.version().value()
    assert_equal(version[0], UInt32(1))
    assert_equal(version[1], UInt32(5))
    var comments = h.comments()
    assert_equal(len(comments), 3)
    assert_equal(String(comments[0]), "")
    assert_equal(String(comments[1]), "two\tlines")
    assert_equal(String(comments[2]), "two\tlines")
    var groups = String()
    for rg in h.read_group_records():
        groups.write(rg.get("ID").value())
    assert_equal(groups, "zx")
    assert_equal(String(h.read_group("x").value().get("SM").value()), "new")
    var programs = String()
    for pg in h.program_records():
        programs.write(pg.get("ID").value())
    assert_equal(programs, "abcd")
    var roots = h.program_roots()
    var leaves = h.program_leaves()
    assert_equal(len(roots), 2)
    assert_equal(len(leaves), 2)
    assert_equal(String(roots[0].get("ID").value()), "a")
    assert_equal(String(roots[1].get("ID").value()), "d")
    assert_equal(String(leaves[0].get("ID").value()), "d")
    assert_equal(String(leaves[1].get("ID").value()), "c")
    var n = 0
    for entry in h.references():
        assert_equal(entry.id, n)
        assert_equal(entry.length, 100)
        assert_equal(String(entry.name), "r")
        n += 1
    assert_equal(n, 1)


def test_collections() raises:
    var text = String(
        "@HD\tSO:coordinate\tVN:1.5\n@RG\tID:z\n@CO\t\n@PG\tID:a\n"
        "@RG\tID:x\tSM:old\tSM:new\n@PG\tID:b\tPP:a\n@CO\ttwo\tlines\n"
        "@PG\tID:c\tPP:b\n@PG\tID:d\n@SQ\tSN:r\tLN:100\n@CO\ttwo\tlines\n"
    )
    var sam = SamReader(MemoryReader(text), capacity=1)
    var bam = BamReader(MemoryReader(member(header(text, 1))), capacity=1)
    check_collections(sam.header())
    check_collections(bam.header())


def test_program_graph() raises:
    var text = String("@PG\tID:a\tPP:b\n@PG\tID:b\n@PG\tID:c\tPP:b\n")
    var r = SamReader(MemoryReader(text))
    var leaves = r.header().program_leaves()
    assert_equal(len(leaves), 2)
    assert_equal(String(leaves[0].get("ID").value()), "a")
    assert_equal(String(leaves[1].get("ID").value()), "c")
    for bad in [
        "@PG\tID:a\tPP:missing\n",
        "@PG\tID:a\tPP:a\n",
        "@PG\tID:a\tPP:b\n@PG\tID:b\tPP:a\n",
        "@PG\tID:z\tPP:a\n@PG\tID:a\tPP:b\n@PG\tID:b\tPP:a\n",
    ]:
        var sam = SamReader(MemoryReader(bad))
        var bam = BamReader(MemoryReader(member(header(bad))))
        assert_true(sam.header().program("a"))
        with assert_raises():
            _ = sam.header().program_leaves()
        with assert_raises():
            _ = bam.header().program_leaves()


def test_version_and_keys() raises:
    for bad in [
        "@HD\tVN:4294967296.0\n",
        "@HD\tVN:1.4294967296\n",
        "@HD\tVN:1.6\t\n",
        "@RG\tID:x\tSM:one\tSM:two\n",
        "@HD\tVN:1.6\n@RG\tID:x\tSM:one\tSM:two\n",
        "@HD\tVN:1.5\n@PG\tID:x\n@PG\tID:x\n",
        "@RG\tID:x\n@RG\tID:x\n",
        "@SQ\tSN:r\tLN:1\n@SQ\tSN:r\tLN:1\n",
        "@PG\tPN:missing\n",
        "@SQ\tSN:r\n",
        "@RG\tID:r\tSM:\n",
    ]:
        with assert_raises():
            _ = SamReader(MemoryReader(bad))
        with assert_raises():
            _ = BamReader(MemoryReader(member(header(bad))))
    var legacy = SamReader(
        MemoryReader("@HD\tVN:1.5\tVN:1.6\n@RG\tID:r\tSM:1\tSM:2\n")
    )
    assert_equal(legacy.header().version().value()[1], UInt32(6))
    assert_equal(
        String(legacy.header().read_group("r").value().get("SM").value()), "2"
    )


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
