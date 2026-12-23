"""Stored coordinates on all representations, including logical CG."""

from blazeseq import (
    Alignment,
    AlignmentRecord,
    BamReader,
    CigarKind,
    DecodedAlignment,
    MemoryReader,
    SamReader,
)
from std.testing import TestSuite, assert_equal, assert_true

comptime ROOT = "tests/test_data/alignment/"


def check[A: Alignment](ref row: A) raises:
    var symbols = String()
    var q = 0
    var r = 0
    for pair in row.aligned_pairs(include_gaps=True):
        symbols.write(pair.kind)
        if case .some(query) = pair.query:
            assert_equal(query, q)
            var hit = row.project_query(q).value()
            assert_equal(hit.kind, pair.kind)
            assert_equal(hit.reference.or_else(-1), pair.reference.or_else(-1))
            assert_equal(
                row.reference_position(q).or_else(-1),
                pair.reference.or_else(-1),
            )
            q += 1
        if case .some(reference) = pair.reference:
            assert_equal(reference, r)
            var hit = row.project_reference(r).value()
            assert_equal(hit.kind, pair.kind)
            assert_equal(hit.query.or_else(-1), pair.query.or_else(-1))
            assert_equal(
                row.query_position(r).or_else(-1), pair.query.or_else(-1)
            )
            r += 1
    assert_equal(symbols, "SSMMMIDDNNN====XXXXXX")
    assert_true(not row.project_reference(-1) and not row.project_query(-1))
    assert_true(not row.project_reference(r) and not row.project_query(q))
    var blocks = String()
    for block in row.aligned_blocks():
        blocks.write(
            block.query_start,
            "/",
            block.reference_start,
            "/",
            block.length,
            block.kind,
        )
    assert_equal(blocks, "2/0/3M6/8/4=10/12/6X")
    var aligned = 0
    for pair in row.aligned_pairs():
        assert_true(Bool(pair.reference) and Bool(pair.query))
        aligned += 1
    assert_equal(aligned, 13)


def test_projection() raises:
    var sam = SamReader(
        MemoryReader("q\t16\tref\t1\t60\t1H2S3M1I2D3N1P4=6X1H\t*\t0\t0\t*\t*")
    )
    var bam = BamReader(ROOT + "edges.bam")
    var a = sam.next_view().value()
    var b = bam.next_view().value()
    check(a)
    check(b)
    check(AlignmentRecord(a))
    check(AlignmentRecord(b))
    check(DecodedAlignment(a))
    check(DecodedAlignment(b))


def test_unavailable() raises:
    var sam = SamReader(
        MemoryReader(
            "u\t4\tr\t1\t0\t1M\t*\t0\t0\tA\t*\n"
            "c\t0\tr\t1\t0\t*\t*\t0\t0\tA\t*\n"
            "p\t0\tr\t0\t0\t1M\t*\t0\t0\tA\t*\n"
        )
    )
    var count = 0
    while case .some(row) = sam.next_view():
        assert_true(not row.project_reference(0) and not row.project_query(0))
        for _ in row.aligned_pairs(include_gaps=True):
            raise Error("Unexpected pair")
        for _ in row.aligned_blocks():
            raise Error("Unexpected block")
        count += 1
    assert_equal(count, 3)


def test_sparse_and_long() raises:
    var sam = SamReader(
        MemoryReader("a\t16\tr\t101\t1\t2S1M2147483647N1M\t*\t0\t0\t*\t*")
    )
    var row = sam.next_view().value()
    assert_equal(row.query_position(100).value(), 2)
    assert_equal(row.project_reference(101).value().kind, CigarKind.SKIP)
    assert_equal(row.reference_position(3).value(), 2147483748)
    var count = 0
    for _ in row.aligned_pairs():
        count += 1
    assert_equal(count, 2)
    var bam = BamReader(ROOT + "long.bam")
    var binary = bam.next_view().value()
    assert_equal(binary.query_position(32767).value(), 65534)
    assert_equal(binary.project_query(65535).value().kind, CigarKind.INSERTION)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
