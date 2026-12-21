"""Shared field operations on SAM, packed BAM and retained alignments."""

from std.testing import TestSuite, assert_equal, assert_true
from blazeseq import (
    Alignment,
    AlignmentView,
    AlignmentFlags,
    BamReader,
    SamReader,
    MemoryReader,
)

comptime ROOT = "tests/test_data/alignment/"


def test_masks() raises:
    comptime F = AlignmentFlags
    var masks = [
        F.PAIRED,
        F.PROPER_PAIR,
        F.UNMAPPED,
        F.MATE_UNMAPPED,
        F.REVERSE,
        F.MATE_REVERSE,
        F.FIRST_SEGMENT,
        F.LAST_SEGMENT,
        F.SECONDARY,
        F.QC_FAIL,
        F.DUPLICATE,
        F.SUPPLEMENTARY,
    ]
    for i in range(len(masks)):
        assert_equal(masks[i].bits, UInt16(1 << i))
    var pair = F.PAIRED | F.FIRST_SEGMENT
    var flags = pair | F.MATE_REVERSE | F(0x8000)
    assert_true(flags.contains(pair))
    assert_true(flags.contains(F(0)))
    assert_true(not flags.intersects(F(0)))
    assert_true(flags.intersects(F.REVERSE | F.MATE_REVERSE))
    assert_true(not flags.contains(F.REVERSE | F.MATE_REVERSE))
    assert_true((flags & pair) == pair)
    assert_true((flags ^ pair) == (F.MATE_REVERSE | F(0x8000)))


def check[
    A: Alignment
](
    ref row: A, bases: StringSpan, scores: List[Byte], mut dst: List[Byte]
) raises:
    var i = 0
    for b in row.sequence():
        assert_equal(b, bases.as_bytes()[i])
        i += 1
    assert_equal(i, len(bases.as_bytes()))
    row.sequence().decode_into(dst)
    assert_equal(len(dst), i)
    for j in range(i):
        assert_equal(dst[j], bases.as_bytes()[j])

    i = 0
    for q in row.quality():
        assert_equal(q, scores[i])
        i += 1
    assert_equal(i, len(scores))
    row.quality().decode_into(dst)
    assert_equal(dst, scores)


def check_names[
    o: ImmOrigin, h: ImmOrigin, e: Int
](ref row: AlignmentView[o, h, e]) raises:
    assert_equal(String(row.qname()), "pair1")
    assert_equal(String(row.reference_name()), "chr1")
    assert_equal(String(row.mate_reference_name()), "chr2")
    assert_equal(row.tag("NM").value().as_int(), 1)
    assert_true(not row.tag("RG"))
    var names = String()
    for tag in row.tags():
        names.write(tag.name())
    assert_equal(names, "NMZZXY")


def test_iteration() raises:
    var sam = SamReader(ROOT + "reads.sam", capacity=1)
    var bam = BamReader(ROOT + "reads.bam", capacity=1)
    var dst = List[Byte](capacity=32)
    var text = sam.next_view().value()
    var packed = bam.next_view().value()
    check(text, "ACGTN", [0, 10, 20, 30, 40], dst)
    check(packed, "ACGTN", [0, 10, 20, 30, 40], dst)
    check_names(text)
    check_names(packed)
    var saved_text = text.to_record()
    var saved_packed = packed.to_record()
    check(sam.next_view().value(), "", [], dst)
    check(bam.next_view().value(), "", [], dst)
    check(sam.next_view().value(), "ACMGRSVTWYHKDBN", [], dst)
    check(bam.next_view().value(), "ACMGRSVTWYHKDBN", [], dst)
    check_names(saved_text.view())
    check_names(saved_packed.view())
    check(saved_text.view(), "ACGTN", [0, 10, 20, 30, 40], dst)
    check(saved_packed.view(), "ACGTN", [0, 10, 20, 30, 40], dst)


def test_stored_orientation() raises:
    var reader = SamReader(
        MemoryReader("r\t16\tref\t1\t60\t2M\t*\t0\t0\tGA\t~!\n")
    )
    var dst = List[Byte]()
    check(reader.next_view().value(), "GA", [93, 0], dst)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
