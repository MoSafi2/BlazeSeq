from blazeseq.fastq import FastqReader
from blazeseq.io import MemoryReader
from std.testing import assert_equal, assert_true, TestSuite


def test_resume() raises:
    for size in range(1, 45):
        var reader = FastqReader[MemoryReader,grow=True](
            MemoryReader("@a\nTT\n+\n##\n@b\r\nACGT\r\n+\r\nIIII"),capacity=size
        )
        var first = reader.src.scan().value()
        assert_equal(first.record_end,10)
        _ = reader.src.reader.consume(11)
        var second = reader.src.scan().value()
        assert_equal(second.record_end,17)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
