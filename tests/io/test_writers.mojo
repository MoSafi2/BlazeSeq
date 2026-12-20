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


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
