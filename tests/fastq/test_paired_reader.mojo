from blazeseq.fastq import PairedFastqReader, PairError
from blazeseq.io import MemoryReader
from std.testing import assert_equal, assert_raises, TestSuite

comptime A = "@a\nC\n+\n!\n"
comptime B = "@b\nT\n+\nI\n"


def walk(x: String, y: String, mode: Int = 0) raises -> Int:
    var n = 0
    with PairedFastqReader(MemoryReader(x), MemoryReader(y)) as pairs:
        for a, b in pairs:
            assert_equal(String(a.id()), "a")
            assert_equal(String(b.id()), "b")
            n += 1
            if mode == 1:
                break
            if mode == 2:
                return n
            if mode == 3:
                raise Error("body")
    return n


def test_paired() raises:
    assert_equal(walk("", ""), 0)
    assert_equal(walk(A, B), 1)
    with assert_raises(contains="pair 2 (R1)"):
        _ = walk(A, B + B)
    with assert_raises(contains="pair 2 (R2)"):
        _ = walk(A + A, B)
    for mode in [1, 2]:
        with assert_raises(contains="Incomplete traversal"):
            _ = walk(A, B, mode)
    with assert_raises(contains="body"):
        _ = walk(A, B, 3)
    with assert_raises(contains="Unexpected end"):
        _ = walk(A, "@bad\n")


def test_direct() raises:
    var reader = PairedFastqReader(MemoryReader(A), MemoryReader(B + B))
    var n = 0
    try:
        while case .some(pair) = reader.next_view():
            n += len(pair[0])
    except e:
        assert_equal(e.kind, PairError.MISMATCH)
        assert_equal(e.number, 2)
        assert_equal(n, 1)
        return
    raise Error("Expected mismatch")


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()


def test_budget() raises:
    var gz = String("tests/test_data/inflate/reads")
    var plain = String("tests/test_data/fastq_parser/example.fastq")
    for left in [plain, gz]:
        for right in [plain, gz]:
            for n in [1, 2, 3, 4, 0]:
                var pair = PairedFastqReader(left, right, threads=n)
                ref a = pair.left.src.reader.source.multi
                ref b = pair.right.src.reader.source.multi
                if n > 1 and left == gz and right == plain:
                    assert_equal(a.value().workers, n)
                if n == 4 and left == gz and right == gz:
                    assert_equal(a.value().workers, 2)
                    assert_equal(b.value().workers, 2)
                if n == 3 and left == gz and right == gz:
                    assert_equal(a.value().workers, 2)
                    assert_equal(Bool(b), False)
                var count = 0
                while case .some(row) = pair.next_view():
                    if len(row[0]):
                        count += 1
                assert_equal(count, 3)
