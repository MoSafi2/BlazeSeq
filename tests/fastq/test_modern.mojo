from blazeseq.fastq import FastqReader
from blazeseq.io import MemoryReader
from std.testing import assert_equal, assert_true, TestSuite


def test_resume() raises:
    for size in range(1, 45):
        var reader = FastqReader[MemoryReader, grow=True](
            MemoryReader("@a\nTT\n+\n##\n@b\r\nACGT\r\n+\r\nIIII"),
            capacity=size,
        )
        var first = reader.src.scan().value()
        assert_equal(first.record_end, 10)
        _ = reader.src.reader.consume(11)
        var second = reader.src.scan().value()
        assert_equal(second.record_end, 17)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()


def test_borrowing() raises:
    var s = "@ x \r\nAC\r\n+\r\nII\r\n"
    var a = FastqReader(MemoryReader(s + s))
    var b = FastqReader(MemoryReader(s))
    for i, row in a.views().enumerate(start=7):
        assert_equal(i, 7)
        assert_equal(String(row.id()), "x")
        break
    var count = 0
    for l, r in a.views().zip(b.views()):
        assert_equal(String(l.sequence()), String(r.sequence()))
        count += 1
    assert_equal(count, 1)
    var c = FastqReader(MemoryReader(s + "!bad\nA\n+\nI\n" + s))
    try:
        while case .some(row) = c.next_view():
            if String(row.quality()) != "II":
                count = -10
            count += 1
    except e:
        assert_equal(e.record_number, 2)
        assert_equal(count, 2)
        return
    raise Error("missing late error")
