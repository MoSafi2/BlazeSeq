from blazeseq import (
    open_writer,
    GzipEncoder,
    FaiRecord,
    FastqRecord,
    FastaRecord,
)
from blazeseq.byte_string import BString
from blazeseq.io import GzipReader, MemoryReader, read_into_span
from std.os import remove
from std.pathlib import Path


from std.testing import assert_equal, assert_raises, TestSuite
from blazeseq import BufferedWriter, WriterBackend, WriterHandle


@fieldwise_init
struct Trace(Movable):
    var data: List[Byte]
    var writes: Int
    var flushes: Int
    var closes: Int

    def __init__(out self):
        self.data = List[Byte]()
        self.writes = 0
        self.flushes = 0
        self.closes = 0


@fieldwise_init
struct Fragmented[o: MutOrigin](WriterBackend):
    var trace: Pointer[Trace, Self.o]
    var step: Int
    var fault: Int

    def write_once(mut self, data: Span[Byte, _]) raises -> Int:
        self.trace[].writes += 1
        if self.fault == 1:
            return 0
        if self.fault == 2:
            return -1
        if self.fault == 3:
            return len(data) + 1
        var n = min(len(data), self.step)
        self.trace[].data.extend(data[:n])
        if self.fault == 4 and self.trace[].writes == 2:
            raise Error("unknown progress")
        return n

    def flush(mut self) raises:
        self.trace[].flushes += 1
        if self.fault == 5:
            raise Error("sync failure")

    def close(mut self) raises:
        self.trace[].closes += 1
        if self.fault == 6:
            raise Error("close failure")


def test_whole_spans() raises:
    for size in range(1, 12):
        for step in range(1, 13):
            var t = Trace()
            with BufferedWriter(
                Fragmented(Pointer(to=t), step, 0), capacity=size
            ) as w:
                w.write_bytes("".as_bytes())
                w.write_bytes("abcdefghi".as_bytes()[: min(size, 9)])
                assert_equal(w.bytes_written(), 0)
                w.write_bytes("0123456789ab".as_bytes())
                assert_equal(w.bytes_written(), min(size, 9) + 12)
                w.write("X", 2)
                w.flush()
                w.flush()
            var expected = List("abcdefghi".as_bytes()[: min(size, 9)])
            expected.extend("0123456789abX2".as_bytes())
            assert_equal(t.data, expected)
            assert_equal(t.flushes, 2)
            assert_equal(t.closes, 1)


def test_invalid_progress() raises:
    for fault in range(1, 4):
        var t = Trace()
        with assert_raises(contains="Invalid write_once"):
            with BufferedWriter(Fragmented(Pointer(to=t), 1, fault)) as w:
                w.write("pending")
        assert_equal(t.writes, 1)
        assert_equal(t.closes, 0)


def test_poisoned_formatting() raises:
    var t = Trace()
    with assert_raises(contains="unknown progress"):
        with BufferedWriter(Fragmented(Pointer(to=t), 2, 4), capacity=1) as w:
            with assert_raises(contains="unknown progress"):
                w.write("abcdef", "never")
            assert_equal(w.bytes_written(), 2)
            with assert_raises(contains="unknown progress"):
                w.flush()
            with assert_raises(contains="unknown progress"):
                w.write("again")
    assert_equal(t.writes, 2)
    assert_equal(t.data, List("abcd".as_bytes()))
    assert_equal(t.closes, 0)


def _early(mut trace: Trace, fault: Int) raises:
    with BufferedWriter(Fragmented(Pointer(to=trace), 2, fault)) as w:
        w.write("pending")
        return


def test_return_and_body_error() raises:
    var t = Trace()
    _early(t, 0)
    assert_equal(t.data, List("pending".as_bytes()))
    assert_equal(t.closes, 1)
    with assert_raises(contains="close failure"):
        _early(t, 6)
    assert_equal(t.closes, 2)
    for fault in [0, 6]:
        var trace = Trace()
        with assert_raises(contains="body"):
            with BufferedWriter(Fragmented(Pointer(to=trace), 2, fault)) as w:
                w.write("pending")
                raise Error("body")
        assert_equal(trace.data, List("pending".as_bytes()))
        assert_equal(trace.closes, 1)


def test_flush_failure() raises:
    var t = Trace()
    with assert_raises(contains="sync failure"):
        with BufferedWriter(Fragmented(Pointer(to=t), 3, 5)) as w:
            w.write("value")
            w.flush()
    assert_equal(t.flushes, 1)
    assert_equal(t.closes, 0)


def test_scope_expiry() raises:
    var t = Trace()
    var scope = BufferedWriter(Fragmented(Pointer(to=t), 1, 0))
    var saved: WriterHandle[Fragmented[origin_of(t)]]
    with scope as w:
        saved = w^
    with assert_raises(contains="closed"):
        saved.write("late")
    with assert_raises(contains="already used"):
        with scope as again:
            again.write("late")
    assert_equal(t.writes, 0)
    assert_equal(t.closes, 1)


def _decode(data: List[Byte], expected: Span[Byte, _]) raises:
    var decoder = GzipReader(MemoryReader(data[:]), chunk=1024)
    var buf = List[Byte](fill=0, length=len(expected) + 1)
    var n = 0
    while n < len(buf):
        var got = Int(read_into_span(decoder, Span(buf), len(buf) - n, n))
        if not got:
            break
        n += got
    assert_equal(n, len(expected))
    assert_equal(List(buf[:n]), List(expected))
    assert_equal(Int(read_into_span(decoder, Span(buf), len(buf))), 0)


def test_memory_and_record_boundaries() raises:
    var data = List("prefix".as_bytes())
    var row = FaiRecord(BString(String("x")), 4, 3, 4, 5, None)
    var row6 = FaiRecord(BString(String("y")), 4, 3, 4, 5, Int64(9))
    with open_writer(data, capacity=3) as w:
        w.write(row, row6)
    assert_equal(
        data, List("prefixx\t4\t3\t4\t5\ny\t4\t3\t4\t5\t9\n".as_bytes())
    )
    data.clear()
    var fq = FastqRecord("@r\nACGT\n+\nIIII\n")
    assert_equal(
        String(FastqRecord("@@r\nACGT\n+\nIIII\n")),
        String("@@r\nACGT\n+\nIIII\n"),
    )
    var fa = FastaRecord("r", "ACGT")
    with open_writer(data) as w:
        w.write(fa, fa, fq, fq.view())
    assert_equal(
        data,
        List(
            ">r\nACGT\n>r\nACGT\n@r\nACGT\n+\nIIII\n@r\nACGT\n+\nIIII\n"
            .as_bytes()
        ),
    )


def test_output_selection_and_file_ownership() raises:
    var path = "tests/test_data/checked-output.gz"
    with open_writer(Path(path), compression=.plain, level=45) as w:
        w.write("keep")
    for level in [-1, 10]:
        with assert_raises(contains="level"):
            _ = open_writer(path, level=level)
    with assert_raises(contains="capacity"):
        _ = open_writer(path, capacity=0)
    with open(path, "r") as file:
        assert_equal(file.read(), String("keep"))
    with open(path, "w") as file:
        with open_writer(file) as w:
            w.write("abc")
        assert_equal(file.write_once("def".as_bytes()), 3)
    with open(path, "r") as file:
        assert_equal(file.read(), String("abcdef"))
    with open_writer(path) as w:
        w.write("compressed")
    with open(path, "r") as file:
        _decode(file.read_bytes(), "compressed".as_bytes())
    remove(path)


def test_gzip_fragmentation_and_levels() raises:
    var data = List[Byte](length=131099, fill=0)
    var x: UInt32 = 41
    for i in range(len(data)):
        x = x * 1664525 + 1013904223
        data[i] = Byte(x >> 24)
    for level in [0, 1, 9]:
        var t = Trace()
        var encoder = GzipEncoder(Fragmented(Pointer(to=t), 7, 0), level=level)
        with BufferedWriter(encoder^, capacity=32) as w:
            w.write_bytes(data[:65535])
            w.flush()
            w.flush()
            w.write_bytes(data[65535:])
            assert_equal(w.bytes_written(), len(data))
        assert_equal(t.flushes, 2)
        assert_equal(t.closes, 1)
        _decode(t.data, data[:])
    var output = List[Byte]()
    with open_writer(output, compression=.gzip) as w:
        w.write("")
    _decode(output, "".as_bytes())


def test_gzip_terminal_failure() raises:
    var t = Trace()
    var encoder = GzipEncoder(Fragmented(Pointer(to=t), 1, 4))
    with assert_raises(contains="unknown progress"):
        _ = encoder.write_once("abc".as_bytes())
    with assert_raises(contains="unknown progress"):
        encoder.close()
    assert_equal(t.writes, 2)
    assert_equal(t.closes, 0)


def test_bgzf_parallel_sink_failure() raises:
    from blazeseq.io.bgzf_writer import BgzfEncoder

    var data = List[Byte](length=650000, fill=42)
    var t = Trace()
    with assert_raises(contains="unknown progress"):
        var encoder = BgzfEncoder(Fragmented(Pointer(to=t), 1, 4), workers=4)
        with BufferedWriter(encoder^, capacity=32) as w:
            with assert_raises(contains="unknown progress"):
                w.write_bytes(data)
            with assert_raises(contains="unknown progress"):
                w.flush()
    # Outstanding workers must be joined without replay or EOF.
    assert_equal(t.writes, 2)
    assert_equal(t.closes, 0)
    var good = Trace()
    var dst = BgzfEncoder(Fragmented(Pointer(to=good), 7, 0), workers=4)
    with BufferedWriter(dst^, capacity=32) as w:
        w.write_bytes(data)
    assert_equal(good.closes, 1)
    _decode(good.data, data[:])


def test_abandon_bgzf_with_pending_jobs() raises:
    from blazeseq.io.bgzf_writer import BgzfEncoder, BLOCK

    var t = Trace()
    var data = List[Byte](length=BLOCK, fill=42)
    for _ in range(8):
        var encoder = BgzfEncoder(Fragmented(Pointer(to=t), 1, 0), workers=4)
        for _ in range(5):
            assert_equal(encoder.write_once(data[:]), BLOCK)
        # Drop a partial ring without flushing. No sink calls are allowed.
    assert_equal(t.writes, 0)
    assert_equal(t.closes, 0)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
