"""Check the rolling minimizer deque against direct enumeration."""

from std.testing import assert_equal, TestSuite
from examples.minimizers_gpu.cpu import K, W, WIDTH, mix, Sketch


def sketch_inputs() -> List[String]:
    var motif = String("ACCGATGTCAGCTAGATCCAGGAT")
    var queries: List[String] = [
        String("A") * 23,
        motif.copy(),
        String("T") * 25,
        "ATCCTGGATCTAGCTGACATCGGT",
        "NNNN",
        motif + "N" + motif,
        String("ACGT") * 53,
        String("A") * 5000,
        String("C") * 2047 + "N" + String("TGAC") * 1024,
        String("ACGT") * 10000,
        "N" + motif + "N",
    ]
    return queries^


def direct(seq: Span[Byte, _]) -> Sketch:
    """Rebuild each k-mer from scratch, without a rolling code or deque."""
    var result = Sketch()
    var last = -1
    for start in range(len(seq) - WIDTH + 1):
        var best = UInt64.max
        var position = -1
        var valid = True
        for j in range(start, start + W):
            var f: UInt64 = 0
            var r: UInt64 = 0
            for i in range(K):
                var c = seq[j + i]
                if c == 78:
                    valid = False
                var b = UInt64(
                    0 if c == 65 else 1 if c == 67 else 2 if c == 71 else 3
                )
                f = 4 * f + b
                r |= (3 - b) << UInt64(2 * i)
            var h = mix(min(f, r))
            if h <= best:
                best = h
                position = j
        if valid and position != last:
            result.append(best, position)
            last = position
    return result^


def test_rules() raises:
    assert_equal(mix(0x06C6C6C6), UInt64(11971680987416615399))
    var s = Sketch()
    s.extract((String("A") * 25).as_bytes())
    var pos: List[UInt32] = [9, 10]
    assert_equal(s.positions, pos)
    var hashes: List[UInt64] = [0, 0]
    assert_equal(s.hashes, hashes)
    assert_equal(len(direct(String("").as_bytes()).hashes), 0)


def test_sketches() raises:
    var queries = sketch_inputs()
    for q in queries:
        var expected = direct(q.as_bytes())
        var actual = Sketch()
        actual.extract(q.as_bytes())
        assert_equal(actual.positions, expected.positions)
        assert_equal(actual.hashes, expected.hashes)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
