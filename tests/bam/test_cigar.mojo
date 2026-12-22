"""CIGAR operations, exact coordinates and one-base overlap conventions."""

from blazeseq import (
    Alignment,
    BamReader,
    CigarOp,
    CigarKind,
    MemoryReader,
    SamReader,
)
from std.testing import TestSuite, assert_equal, assert_true

comptime ROOT = "tests/test_data/alignment/"


def check_ops[A: Alignment](ref row: A) raises:
    var cigar = row.cigar()
    assert_equal(len(cigar), 10)
    var expected = [
        CigarKind.HARD_CLIP,
        CigarKind.SOFT_CLIP,
        CigarKind.MATCH,
        CigarKind.INSERTION,
        CigarKind.DELETION,
        CigarKind.SKIP,
        CigarKind.PAD,
        CigarKind.EQUAL,
        CigarKind.MISMATCH,
        CigarKind.HARD_CLIP,
    ]
    var lengths = [1, 2, 3, 1, 2, 3, 1, 4, 6, 1]
    var decoded = List[CigarOp]()
    cigar.decode_into(decoded)
    cigar.decode_into(decoded)
    assert_equal(len(decoded), len(cigar))
    var text = String()
    var i = 0
    for op in cigar:
        assert_equal(decoded[i].kind, expected[i])
        assert_equal(decoded[i].length, lengths[i])
        assert_equal(op.kind, expected[i])
        assert_equal(op.length, lengths[i])
        assert_equal(op.kind.consumes_query(), i in [1, 2, 3, 7, 8])
        assert_equal(op.kind.consumes_reference(), i in [2, 4, 5, 7, 8])
        text.write(op)
        i += 1
    assert_equal(i, len(cigar))
    assert_equal(text, "1H2S3M1I2D3N1P4=6X1H")
    assert_equal(String(cigar.checked()), text)
    assert_equal(row.query_length(), 16)
    assert_equal(row.reference_span(), 18)
    assert_equal(row.alignment_end().value(), 18)
    assert_equal(row.overlap_end().value(), 18)


def test_all_operations() raises:
    var sam = SamReader(
        MemoryReader("q\t0\tref\t1\t60\t1H2S3M1I2D3N1P4=6X1H\t*\t0\t0\t*\t*\n"),
        capacity=1,
    )
    var text = sam.next_view().value()
    assert_equal(text.sequence_length(), 0)
    check_ops(text)
    var saved = text.to_record()
    assert_true(not sam.next_view())
    check_ops(saved.view())
    var bam = BamReader(ROOT + "edges.bam", capacity=1)
    var binary = bam.next_view().value()
    check_ops(binary)
    var retained = binary.to_record()
    var it = binary.cigar().__iter__()
    var first = it.__next__()
    var inline_row = bam.next_view().value()
    assert_equal(first.kind.code, Byte(72))
    check_ops(retained.view())
    assert_equal(len(inline_row.cigar()), 65535)
    assert_equal(inline_row.query_length(), 65535)
    assert_equal(inline_row.reference_span(), 32768)
    assert_equal(inline_row.alignment_end().value(), 32769)


def test_logical_long_cigar() raises:
    var bam = BamReader(ROOT + "long.bam", capacity=1)
    var record = bam.next_record()
    var row = record.value().view()
    assert_equal(len(row.cigar()), 65536)
    assert_equal(row.reference_span(), 32768)
    assert_equal(row.query_length(), 65536)
    assert_equal(row.alignment_end().value(), 32768)
    var i = 0
    for op in row.cigar():
        assert_equal(
            op.kind, CigarKind.MATCH if i % 2 == 0 else CigarKind.INSERTION
        )
        assert_equal(op.length, 1)
        i += 1
    assert_equal(i, 65536)


def test_coordinates() raises:
    var reader = SamReader(
        MemoryReader(
            "a\t0\tref\t11\t60\t2S13I1H\t*\t0\t0\t*\t*\n"
            "b\t4\tref\t11\t60\t15M\t*\t0\t0\t*\t*\n"
            "c\t0\tref\t11\t60\t*\t*\t0\t0\tA\t!\n"
            "d\t0\tref\t0\t60\t5M\t*\t0\t0\t*\t*\n"
            "e\t16\tref\t2147483647\t60\t2147483647N12D\t*\t0\t0\t*\t*\n"
        )
    )
    var zero = reader.next_view().value()
    assert_equal(zero.query_length(), 15)
    assert_equal(zero.reference_span(), 0)
    assert_equal(zero.alignment_end().value(), 10)
    assert_equal(zero.overlap_end().value(), 11)
    var unmapped = reader.next_view().value()
    assert_equal(unmapped.reference_span(), 15)
    assert_true(not unmapped.alignment_end())
    assert_equal(unmapped.overlap_end().value(), 11)
    var missing = reader.next_view().value()
    assert_true(not missing.alignment_end())
    assert_equal(missing.overlap_end().value(), 11)
    assert_equal(missing.query_length(), 0)
    assert_equal(missing.sequence_length(), 1)
    assert_equal(len(missing.cigar()), 0)
    for _ in missing.cigar():
        raise Error("Unexpected operation")
    var unplaced = reader.next_view().value()
    assert_true(not unplaced.alignment_end())
    assert_true(not unplaced.overlap_end())
    var wide = reader.next_view().value()
    assert_equal(wide.alignment_end().value(), 4294967305)
    assert_equal(wide.query_length(), 0)
    assert_equal(wide.reference_span(), 2147483659)
    var text = String()
    for op in wide.cigar():
        text.write(op)
    assert_equal(text, "2147483647N12D")


def test_missing_bam_cigar() raises:
    var reader = BamReader(ROOT + "reads.bam")
    _ = reader.next_view()
    var unplaced = reader.next_view().value()
    assert_equal(len(unplaced.cigar()), 0)
    var dst: List[CigarOp] = [CigarOp(1, CigarKind.MATCH)]
    unplaced.cigar().decode_into(dst)
    assert_equal(len(dst), 0)
    assert_true(not unplaced.alignment_end())
    assert_true(not unplaced.overlap_end())
    var placed = reader.next_view().value()
    assert_true(not placed.alignment_end())
    assert_equal(placed.overlap_end().value(), 100)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
