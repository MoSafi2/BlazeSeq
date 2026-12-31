from blazeseq.io import GzipDecoder, BytesIO, read_into_span
from std.testing import TestSuite, assert_equal, assert_raises

comptime ROOT = "tests/test_data/inflate/"


def check(name: String, n: Int) raises:
    var stream = GzipDecoder(open(ROOT + name, "r"), chunk=17)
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


def test_parallel_route() raises:
    for workers in [1, 2, 4, 0]:
        var src = GzipDecoder(ROOT + "concat", threads=workers)
        if workers == 2 or workers == 4:
            assert_equal(src.multi.value().workers, workers)
        var buffer = List[Byte](length=65537, fill=0)
        var count = 0
        while True:
            var got = Int(read_into_span(src, Span(buffer), 65537))
            if not got:
                break
            for i in range(got):
                if buffer[i] != Byte(count % 251):
                    raise Error("wrong byte")
                count += 1
        assert_equal(count, 65536)


def test_gzip_from_later_member() raises:
    # The first member occupies 359 bytes and expands to 8193 bytes.
    var file = open(ROOT + "concat", "r")
    _ = file.seek(359)
    var src = GzipDecoder(file^, threads=4)
    src.enable(4)  # Explicit requests must also respect the starting offset.
    assert_equal(Bool(src.multi), False)
    var buffer = List[Byte](length=65536, fill=0)
    var n = 0
    while True:
        var got = Int(read_into_span(src, Span(buffer), len(buffer)))
        if not got:
            break
        for i in range(got):
            assert_equal(buffer[i], Byte((8193 + n + i) % 251))
        n += got
    assert_equal(n, 65536 - 8193)
