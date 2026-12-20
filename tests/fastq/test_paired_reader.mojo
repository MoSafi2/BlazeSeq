from blazeseq.fastq import PairedFastqReader, PairError
from blazeseq.io import ByteSink, MemoryReader, Reader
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
                ref a = pair._left.src.reader.source.multi
                ref b = pair._right.src.reader.source.multi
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


@fieldwise_init
struct _SinglePairSource(Reader):
    comptime requires_init = False
    var calls: Int

    def read_into(mut self, mut dst: Some[ByteSink]) raises:
        self.calls += 1
        if self.calls == 1:
            dst.extend(String(A).as_bytes())


def _walk_counted(
    mut reader: PairedFastqReader[_SinglePairSource, _SinglePairSource],
    mode: Int,
) raises:
    with reader as pairs:
        for a, b in pairs:
            assert_equal(len(a), len(b))
            if mode == 1:
                break
            if mode == 2:
                return
            if mode == 3:
                raise Error("body")


def test_scope_exit_does_not_probe_eof() raises:
    for mode in range(4):
        var reader = PairedFastqReader(
            _SinglePairSource(0), _SinglePairSource(0)
        )
        if mode == 0:
            _walk_counted(reader, mode)
        else:
            with assert_raises(
                contains="body" if mode == 3 else "Incomplete traversal"
            ):
                _walk_counted(reader, mode)
        # Only a complete traversal should request EOF after the single pair.
        var expected = 2 if mode == 0 else 1
        assert_equal(reader._left.src.reader.source.calls, expected)
        assert_equal(reader._right.src.reader.source.calls, expected)


def test_resume_after_incomplete_scope() raises:
    var reader = PairedFastqReader(MemoryReader(A + A), MemoryReader(B))
    with assert_raises(contains="Incomplete traversal at pair 2"):
        with reader as pairs:
            for a, b in pairs:
                assert_equal(len(a), len(b))
                break
    with assert_raises(contains="pair 2 (R2)"):
        with reader as pairs:
            for _ in pairs:
                raise Error("Unexpected extra pair")


def test_asymmetric_growth_and_fixed_limit() raises:
    var long_row = (
        String("@a\n")
        + String("A") * 140000
        + "\n+\n"
        + String("I") * 140000
        + "\n"
    )
    var pairs = PairedFastqReader(
        MemoryReader(long_row.copy()), MemoryReader(String(B))
    )
    var pair = pairs.next_view().value()
    assert_equal(len(pair[0]), 140000)
    assert_equal(len(pair[1]), 1)
    assert_equal(pairs._right.src.reader.capacity(), 256 * 1024)
    assert_equal(pairs._left.src.reader.capacity(), 512 * 1024)
    assert_equal(pairs._left.src.maximum, 256 * 1024 * 1024)
    var fixed = PairedFastqReader(
        MemoryReader(String(A)),
        MemoryReader(long_row^),
        capacity=16,
        max_capacity=16,
    )
    with assert_raises(contains="maximum buffer capacity"):
        _ = fixed.next_view()
