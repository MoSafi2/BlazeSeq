from blazeseq.io import (
    VirtualOffset,
    BgzfBackend,
    BgzfReader,
    FileReader,
    MemoryReader,
    Reader,
    ByteSink,
    read_into_span,
)
from blazeseq.io.bgzf_backend import _Decoder
from std.pathlib import Path
from std.sys.info import CompilationTarget
from std.testing import TestSuite, assert_equal, assert_true, assert_raises


# Independent fixtures generated with Python zlib.compress(raw, wbits=-15)
# and the BGZF header, CRC32 and ISIZE packed in little-endian order.
def _prefix(size: Byte) -> List[Byte]:
    return [31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, size, 0]


def abc() -> List[Byte]:
    var data = _prefix(30)
    data.extend([75, 76, 74, 6, 0, 194, 65, 36, 53, 3, 0, 0, 0])
    return data^


def extra() -> List[Byte]:
    # Put an unrelated XY subfield before BC.
    var data = abc()
    var result = List(data[:10])
    result.extend([11, 0, 88, 89, 1, 0, 33, 66, 67, 2, 0, 35, 0])
    result.extend(data[18:])
    return result^


def empty() -> List[Byte]:
    var data = _prefix(27)
    data.append(3)
    data.resize(28, 0)
    return data^


def full() -> List[Byte]:
    var data = _prefix(104)
    data.extend([237, 193, 129, 0, 0, 0, 0, 128, 32, 201, 253, 89, 22, 169, 10])
    data.resize(96, 0)
    data.extend([106, 29, 120, 248, 96, 0, 0, 1, 0])
    return data^


def test_empty_members_and_small_reads() raises:
    for mode in [BgzfBackend.libdeflate, BgzfBackend.zlib]:
        var data = abc()
        data.extend(empty())
        data.extend(extra())
        data.extend(empty())
        var r = BgzfReader(MemoryReader(data^), backend=mode)
        var buf = List[Byte](length=1, fill=0)
        for i in range(6):
            assert_equal(read_into_span(r, Span(buf), 1), UInt64(1))
            assert_equal(buf[0], Byte(97 + i % 3))
        assert_equal(read_into_span(r, Span(buf), 1), UInt64(0))
        assert_true(r.exhausted())
        assert_true(not r.missing_eof_marker())


def test_prepositioned_source() raises:
    var file = FileReader(Path("tests/test_data/alignment/reads.bam"))
    var header = file.read_bytes(18)
    var second = 1 + Int(header[16]) + 256 * Int(header[17])
    file.seek(second)
    var bgzf = BgzfReader(file^)
    assert_true(bgzf.tell() == VirtualOffset(second, 0))

    for workers in [1, 3]:
        var data = full()
        var start = len(data)
        data.extend(abc())
        var src = MemoryReader(data^)
        src.seek(start)
        var reader = BgzfReader(src^, workers=workers)
        var saved = reader.tell()
        assert_true(saved == VirtualOffset(start, 0))
        var buf = List[Byte](length=1, fill=0)
        for _ in range(2):
            assert_equal(read_into_span(reader, Span(buf), 1), UInt64(1))
            assert_equal(buf[0], Byte(97))
            reader.seek(saved)

    var exhausted = MemoryReader(abc())
    exhausted.seek(len(abc()))
    var empty_reader = BgzfReader(exhausted^)
    var dst = List[Byte](length=1, fill=0)
    with assert_raises(contains="Empty BGZF input"):
        _ = read_into_span(empty_reader, Span(dst), 1)


def test_full() raises:
    for mode in [BgzfBackend.libdeflate, BgzfBackend.zlib]:
        var r = BgzfReader(MemoryReader(full()), backend=mode)
        var buf = List[Byte](length=65536, fill=0)
        assert_equal(read_into_span(r, Span(buf), 65536), UInt64(65536))
        assert_true(r.tell() == VirtualOffset(len(full()), 0))
        r.seek(VirtualOffset(0, 65535))
        assert_equal(read_into_span(r, Span(buf), 1), UInt64(1))
        for b in buf:
            assert_equal(b, Byte(84))
        assert_equal(read_into_span(r, Span(buf), 65536), UInt64(0))
        assert_true(r.missing_eof_marker())


def test_bad_member_after_valid() raises:
    for mode in [BgzfBackend.libdeflate, BgzfBackend.zlib]:
        for i in [0, 12, 14, 16, 23, 27]:
            var data = abc()
            var bad = abc()
            bad[i] ^= 1
            data.extend(bad^)
            var r = BgzfReader(MemoryReader(data^), backend=mode)
            var buf = List[Byte](length=64, fill=0)
            assert_equal(read_into_span(r, Span(buf), 64), UInt64(3))
            with assert_raises(contains="compressed byte 31"):
                _ = read_into_span(r, Span(buf), 64)
            with assert_raises(contains="earlier failure"):
                _ = read_into_span(r, Span(buf), 64)


def test_truncated() raises:
    for mode in [BgzfBackend.libdeflate, BgzfBackend.zlib]:
        var data = abc()
        for i in range(len(data)):
            var r = BgzfReader(MemoryReader(data[:i]), backend=mode)
            var buf = List[Byte](length=4, fill=0)
            with assert_raises(contains="BGZF"):
                _ = read_into_span(r, Span(buf), 4)


def test_backend_resolution() raises:
    var default_reader = BgzfReader(MemoryReader(abc()))
    assert_true(default_reader.backend() == BgzfBackend.libdeflate)
    var r = BgzfReader(MemoryReader(abc()), backend=.auto)
    assert_true(r.backend() == BgzfBackend.libdeflate)
    var z = "libz.dylib" if CompilationTarget.is_macos() else "libz.so.1"
    for library in [String("blazeseq-no-such-decoder.so"), String(z)]:
        var fallback = _Decoder(.auto, library)
        assert_true(fallback.backend() == BgzfBackend.zlib)
        var dst = List[Byte](length=65537, fill=0)
        var data = abc()
        fallback.decode(Span(data), Span(dst), 3)
        assert_equal(dst[2], Byte(99))
        with assert_raises(contains="libdeflate unavailable"):
            _ = _Decoder(.libdeflate, library)


def test_trailing_payload_and_isize() raises:
    for mode in [BgzfBackend.libdeflate, BgzfBackend.zlib, BgzfBackend.auto]:
        # Keep a matching ISIZE after the real trailer. Checking only output
        # size would accept this member and silently swallow the extra bytes.
        var padded = abc()
        padded.extend([3, 0, 0, 0])
        padded[16] = 34
        var too_large = abc()
        too_large[29] = 1
        for data in [padded^, too_large^]:
            var r = BgzfReader(MemoryReader(data.copy()), backend=mode)
            var buf = List[Byte](length=64, fill=0)
            with assert_raises(contains="compressed byte 0"):
                _ = read_into_span(r, Span(buf), 64)
            assert_equal(buf[0], Byte(0))


def test_move_after_decode() raises:
    for mode in [BgzfBackend.libdeflate, BgzfBackend.zlib]:
        var data = abc()
        data.extend(abc())
        var r = BgzfReader(MemoryReader(data^), backend=mode)
        var buf = List[Byte](length=3, fill=0)
        assert_equal(read_into_span(r, Span(buf), 3), UInt64(3))
        var moved = r^
        assert_true(moved.backend() == mode)
        assert_equal(read_into_span(moved, Span(buf), 3), UInt64(3))
        assert_equal(buf[0], Byte(97))


def test_parallel_order_and_seek() raises:
    for workers in [0, 65]:
        with assert_raises(contains="BGZF workers"):
            _ = BgzfReader(MemoryReader(abc()), workers=workers)
    for mode in [BgzfBackend.libdeflate, BgzfBackend.zlib]:
        var data = List[Byte]()
        for _ in range(13):
            data.extend(abc())
            data.extend(empty())
            data.extend(full())
        var tail = len(data)
        data.extend(empty())
        var reader = BgzfReader(MemoryReader(data^), backend=mode, workers=3)
        assert_equal(reader.workers(), 3)
        var buf = List[Byte](length=65536, fill=0)
        var first = reader.tell()
        assert_equal(read_into_span(reader, Span(buf), 1), UInt64(1))
        var mark = reader.tell()
        assert_true(mark == VirtualOffset(0, 1))
        reader.seek(first)
        var moved = reader^
        var stride = len(abc()) + len(empty()) + len(full())
        for i in range(13):
            assert_true(moved.tell() == VirtualOffset(i * stride, 0))
            assert_equal(read_into_span(moved, Span(buf), len(buf)), UInt64(3))
            assert_equal(buf[0], Byte(97))
            assert_true(
                moved.tell() == VirtualOffset(i * stride + len(abc()), 0)
            )
            assert_equal(
                read_into_span(moved, Span(buf), len(buf)), UInt64(65536)
            )
            assert_equal(buf[65535], Byte(84))
        assert_true(moved.tell() == VirtualOffset(tail, 0))
        assert_equal(read_into_span(moved, Span(buf), 1), UInt64(0))
        assert_true(moved.exhausted())
        assert_true(not moved.missing_eof_marker())
        moved.seek(mark)
        assert_equal(read_into_span(moved, Span(buf), len(buf)), UInt64(2))
        assert_equal(buf[0], Byte(98))
        with assert_raises(contains="beyond member"):
            moved.seek(VirtualOffset(0, 4))


def test_parallel_failure_order() raises:
    for mode in [BgzfBackend.libdeflate, BgzfBackend.zlib]:
        for i in [0, 12, 14, 16, 23, 27]:
            var data = abc()
            var bad = abc()
            bad[i] ^= 1
            data.extend(bad^)
            data.extend(abc())
            var reader = BgzfReader(
                MemoryReader(data^), backend=mode, workers=2
            )
            var buf = List[Byte](length=64, fill=0)
            assert_equal(read_into_span(reader, Span(buf), 64), UInt64(3))
            with assert_raises(contains="compressed byte 31"):
                _ = read_into_span(reader, Span(buf), 64)
            with assert_raises(contains="earlier failure"):
                _ = read_into_span(reader, Span(buf), 64)
            reader.seek(VirtualOffset(62, 0))
            assert_equal(read_into_span(reader, Span(buf), 64), UInt64(3))
            assert_equal(read_into_span(reader, Span(buf), 64), UInt64(0))
            assert_true(reader.missing_eof_marker())


@fieldwise_init
struct _ForwardOnly(Reader):
    comptime requires_init = False
    var calls: Int

    def read_into(mut self, mut dst: Some[ByteSink]) raises:
        self.calls += 1
        if self.calls == 1:
            var chunk = abc()
            dst.extend(Span(chunk))
        else:
            raise Error("next input requested")


def test_forward_reader_does_not_probe_future_members() raises:
    var r = BgzfReader(_ForwardOnly(0), workers=4)
    var buf = List[Byte](length=3, fill=0)
    assert_equal(read_into_span(r, Span(buf), 3), UInt64(3))
    assert_equal(r._stream[].input.source.calls, 1)
    with assert_raises(contains="next input requested"):
        _ = read_into_span(r, Span(buf), 3)


def test_grouped_backpressure_and_partial_reads() raises:
    for mode in [BgzfBackend.libdeflate, BgzfBackend.zlib]:
        var data = List[Byte]()
        for _ in range(777):
            data.extend(abc())
        var r = BgzfReader(MemoryReader(data^), backend=mode, workers=3)
        var buf = List[Byte](length=3, fill=0)
        for i in range(777):
            assert_equal(read_into_span(r, Span(buf), 1), UInt64(1))
            assert_true(r.tell() == VirtualOffset(31 * i, 1))
            # No lock-free inspection of the feeder's live source cursor.
            # The caller owns a single group until its last member retires.
            assert_equal(len(r._stream[].groups), 4)
            assert_equal(r._group, (i // 64) % 4)
            assert_equal(r._frame_index, i % 64 + 1)
            assert_equal(read_into_span(r, Span(buf), 2), UInt64(2))
            assert_equal(r._frame_index, i % 64 + 1)
            assert_true(r.tell() == VirtualOffset(31 * (i + 1), 0))
        assert_equal(read_into_span(r, Span(buf), 1), UInt64(0))
        assert_true(r.missing_eof_marker())


def test_grouped_move_seek_and_early_drop() raises:
    var data = List[Byte]()
    for _ in range(525):
        data.extend(full())
    var buf = List[Byte](length=1, fill=0)
    for _ in range(12):
        var r = BgzfReader(MemoryReader(data.copy()), workers=4)
        assert_equal(read_into_span(r, Span(buf), 1), UInt64(1))
        var moved = r^
        moved.seek(VirtualOffset(len(full()) * 10, 0))
        assert_equal(read_into_span(moved, Span(buf), 1), UInt64(1))
        assert_true(moved.tell() == VirtualOffset(len(full()) * 10, 1))


def test_grouped_error_after_wrap_and_seek() raises:
    for mode in [BgzfBackend.libdeflate, BgzfBackend.zlib]:
        var data = List[Byte]()
        for _ in range(131):
            data.extend(abc())
        var bad = abc()
        bad[23] ^= 1
        data.extend(bad^)
        data.extend(abc())
        data.append(31)
        var r = BgzfReader(MemoryReader(data^), backend=mode, workers=2)
        var buf = List[Byte](length=3, fill=0)
        for _ in range(131):
            assert_equal(read_into_span(r, Span(buf), 3), UInt64(3))
        # The CRC error wins over the truncated tail in the same group.
        with assert_raises(contains="compressed byte 4061"):
            _ = read_into_span(r, Span(buf), 3)
        r.seek(VirtualOffset(132 * 31, 1))
        assert_equal(read_into_span(r, Span(buf), 3), UInt64(2))
        with assert_raises(contains="compressed byte 4123"):
            _ = read_into_span(r, Span(buf), 3)


def test_repeated_seek_with_outstanding_groups() raises:
    # Each member gets a distinguishable compressed address. Restart
    # while the old feeder may still be filling or waiting for capacity.
    var data = List[Byte]()
    for _ in range(512):
        data.extend(abc())
        data.extend(extra())
    for workers in [2, 4, 8]:
        var r = BgzfReader(MemoryReader(data.copy()), workers=workers)
        var buf = List[Byte](length=3, fill=0)
        for i in range(24):
            var offset = 67 * ((i * 197) % 512)
            if i % 2:
                offset += 31
            r.seek(VirtualOffset(offset, i % 3))
            assert_equal(read_into_span(r, Span(buf), 3), UInt64(3 - i % 3))
            assert_equal(buf[0], Byte(97 + i % 3))
            assert_true(
                r.tell() == VirtualOffset(offset + (36 if i % 2 else 31), 0)
            )
            assert_equal(read_into_span(r, Span(buf), 3), UInt64(3))
            assert_true(r.tell() == VirtualOffset(offset + 67, 0))


def test_short_range_resumes_and_seek_clears_hint() raises:
    var data = abc()
    data.extend(abc())
    data.extend(extra())
    var r = BgzfReader(MemoryReader(data^), workers=3)
    var buf = List[Byte](length=3, fill=0)
    var start = VirtualOffset(0, 0)
    r.seek(start)
    r._hint_range(start, VirtualOffset(31, 1))
    for _ in range(2):
        assert_equal(read_into_span(r, Span(buf), 3), UInt64(3))
        assert_true(not r._pool.active())
    assert_equal(read_into_span(r, Span(buf), 3), UInt64(3))
    assert_true(r._pool.active())
    r.seek(start)
    assert_equal(read_into_span(r, Span(buf), 3), UInt64(3))
    assert_true(r._pool.active())


def test_parallel_range_boundary_and_resume() raises:
    # Span more than two compressed groups and wrap the slot ring.
    var n = 8500
    var data = List[Byte]()
    for _ in range(n + 4):
        data.extend(abc())
    var r = BgzfReader(MemoryReader(data^), workers=3)
    var buf = List[Byte](length=3, fill=0)
    for within in [0, 1]:
        var start = VirtualOffset(0, 1)
        r.seek(start)
        r._hint_range(start, VirtualOffset(31 * n, within))
        assert_equal(read_into_span(r, Span(buf), 3), UInt64(2))
        for _ in range(n - 1 + within):
            assert_equal(read_into_span(r, Span(buf), 3), UInt64(3))
        # This slot remains owned by the caller until the next refill.
        assert_true(r._pool.active())
        assert_equal(len(r._stream[].groups[r._group].frames), r._frame_index)
        assert_true(r.tell() == VirtualOffset(31 * (n + within), 0))
        assert_equal(read_into_span(r, Span(buf), 3), UInt64(3))
        assert_equal(buf[0], Byte(97))


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
