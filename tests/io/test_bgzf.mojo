from blazeseq.io import BgzfReader, MemoryReader, read_into_span
from std.testing import TestSuite, assert_equal, assert_true, assert_raises


# Independent fixtures generated with Python zlib.compress(raw, wbits=-15)
# and the BGZF header, CRC32 and ISIZE packed in little-endian order.
def abc() -> List[Byte]:
    return [
        31,
        139,
        8,
        4,
        0,
        0,
        0,
        0,
        0,
        255,
        6,
        0,
        66,
        67,
        2,
        0,
        30,
        0,
        75,
        76,
        74,
        6,
        0,
        194,
        65,
        36,
        53,
        3,
        0,
        0,
        0,
    ]


def extra() -> List[Byte]:
    return [
        31,
        139,
        8,
        4,
        0,
        0,
        0,
        0,
        0,
        255,
        11,
        0,
        88,
        89,
        1,
        0,
        33,
        66,
        67,
        2,
        0,
        35,
        0,
        75,
        76,
        74,
        6,
        0,
        194,
        65,
        36,
        53,
        3,
        0,
        0,
        0,
    ]


def empty() -> List[Byte]:
    return [
        31,
        139,
        8,
        4,
        0,
        0,
        0,
        0,
        0,
        255,
        6,
        0,
        66,
        67,
        2,
        0,
        27,
        0,
        3,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
    ]


def full() -> List[Byte]:
    return [
        31,
        139,
        8,
        4,
        0,
        0,
        0,
        0,
        0,
        255,
        6,
        0,
        66,
        67,
        2,
        0,
        104,
        0,
        237,
        193,
        129,
        0,
        0,
        0,
        0,
        128,
        32,
        201,
        253,
        89,
        22,
        169,
        10,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        106,
        29,
        120,
        248,
        96,
        0,
        0,
        1,
        0,
    ]


def test_empty_members_and_small_reads() raises:
    var data = abc()
    data.extend(empty())
    data.extend(extra())
    data.extend(empty())
    var r = BgzfReader(MemoryReader(data^))
    var buf = List[Byte](length=1, fill=0)
    for i in range(6):
        assert_equal(read_into_span(r, Span(buf), 1), UInt64(1))
        assert_equal(buf[0], Byte(97 + i % 3))
    assert_equal(read_into_span(r, Span(buf), 1), UInt64(0))
    assert_true(r.exhausted())
    assert_true(not r.missing_eof_marker())


def test_full() raises:
    var r = BgzfReader(MemoryReader(full()))
    var buf = List[Byte](length=65536, fill=0)
    assert_equal(read_into_span(r, Span(buf), 65536), UInt64(65536))
    for b in buf:
        assert_equal(b, Byte(84))
    assert_equal(read_into_span(r, Span(buf), 65536), UInt64(0))
    assert_true(r.missing_eof_marker())


def test_bad_member_after_valid() raises:
    for i in [0, 12, 14, 16, 23, 27]:
        var data = abc()
        var bad = abc()
        bad[i] ^= 1
        data.extend(bad^)
        var r = BgzfReader(MemoryReader(data^))
        var buf = List[Byte](length=64, fill=0)
        assert_equal(read_into_span(r, Span(buf), 64), UInt64(3))
        with assert_raises(contains="compressed byte 31"):
            _ = read_into_span(r, Span(buf), 64)
        with assert_raises(contains="earlier failure"):
            _ = read_into_span(r, Span(buf), 64)


def test_truncated() raises:
    var data = abc()
    for i in range(len(data)):
        var r = BgzfReader(MemoryReader(data[:i]))
        var buf = List[Byte](length=4, fill=0)
        with assert_raises(contains="BGZF"):
            _ = read_into_span(r, Span(buf), 4)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
