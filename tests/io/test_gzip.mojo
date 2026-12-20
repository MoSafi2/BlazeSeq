from blazeseq.io import GzipReader, FileReader, MemoryReader, read_into_span
from std.pathlib import Path
from std.testing import TestSuite, assert_equal, assert_raises

comptime ROOT = "tests/test_data/inflate/"


def check(name: String, n: Int) raises:
    var stream = GzipReader(FileReader(Path(ROOT + name)), chunk=17)
    var buf = List[Byte](length=n, fill=0)
    var count = 0
    while True:
        var got = Int(read_into_span(stream, Span(buf), n))
        if not got:
            break
        for i in range(got):
            if buf[i] != Byte(count % 251):
                raise Error("wrong byte")
            count += 1
        var moved = stream^
        stream = moved^
    assert_equal(count, 65536)


def test_member_boundaries() raises:
    for size in [1, 257, 65536, 65537]:
        check("valid", size)
        check("concat", size)
    with assert_raises(contains="Truncated"):
        check("truncated", 65536)
    with assert_raises(contains="Invalid gzip"):
        check("broken", 257)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
