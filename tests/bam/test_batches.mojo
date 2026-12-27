"""Consuming batch traversal, lifetime, validation timing and retention."""

from std.testing import TestSuite, assert_equal, assert_raises, assert_true
from blazeseq import (
    Alignment,
    BamBatch,
    BamReader,
    BgzfBackend,
    DecodedAlignment,
    DecodedAlignmentBatch,
    MemoryReader,
)
from test_boundaries import body, frame, header, member, put

comptime ROOT = "tests/test_data/alignment/"


def _input(n: Int) -> List[Byte]:
    var data = header()
    for i in range(n):
        var row = body()
        row[32] = Byte(65 + i)
        row[16] = 1
        row.extend([16, Byte(i)])
        row.extend([90, 90, 90, Byte(97 + i), 0, 88, 89, 66, 115])
        put(row, 1)
        put(row, 10 + i, 2)
        data.extend(frame(row))
    return data^


def _saved() raises -> BamBatch:
    var r = BamReader(decoded=MemoryReader(_input(5)))
    var s = r^.batches(max_records=2)
    var pending = s.next_batch()
    var first = pending.take()
    assert_equal(len(first), 2)
    for batch in s:
        assert_equal(String(batch[0].qname()), "C")
        break
    for batch in s:
        assert_equal(len(batch), 1)
        assert_equal(String(batch[0].qname()), "E")
    assert_true(not s.next_batch())
    return first^


def test_encoded_retention() raises:
    var saved = _saved()
    var record = saved[1].to_record()
    assert_equal(String(record.qname()), "B")
    with assert_raises():
        _ = saved[-1]
    with assert_raises():
        _ = saved[2]


def _check[A: Alignment](ref row: A, i: Int) raises:
    assert_equal(String(row.qname()), String(chr(65 + i)))
    var count = 0
    for _ in row.tags():
        count += 1
    assert_equal(count, 2)
    assert_equal(String(row.tag("ZZ").value().as_string()), String(chr(97 + i)))
    var values = List[Int16]()
    row.tag("XY").value().decode_array_into[DType.int16](values)
    assert_equal(values[0], Int16(10 + i))
    assert_equal(row.quality()[0], Byte(i))
    assert_equal(String(row.sequence()), "A")


def _decoded() raises -> DecodedAlignmentBatch:
    var s = BamReader(decoded=MemoryReader(_input(6))).decoded_batches(
        max_records=3
    )
    var pending = s.next_batch()
    var first = pending.take()
    var other = s.next_batch()
    var last = other.take()
    _check(last[0], 3)
    assert_true(not s.next_batch())
    return first^


def test_pooled_offsets_and_extraction() raises:
    var saved = _decoded()
    var owner = DecodedAlignment(saved[1])
    _check(owner, 1)
    var i = 0
    for row in saved:
        _check(row, i)
        owner.replace(row)
        _check(owner, i)
        i += 1
    assert_equal(i, 3)
    with assert_raises():
        _ = saved[3]


def test_decoded_row_boundaries() raises:
    # A missing row between nonempty rows must borrow no bytes from either.
    var data = _input(1)
    data.extend(frame(body()))
    var last = body()
    last[12] = 1
    last[16] = 1
    put(last, 16)  # 1M
    last.extend([32, 30, 78, 77, 67, 1])  # C, Phred 30, NM:i:1
    data.extend(frame(last))
    var stream = BamReader(decoded=MemoryReader(data^)).decoded_batches()
    var pending = stream.next_batch()
    var batch = pending.take()
    assert_equal(len(batch), 3)
    var missing = batch[1]
    assert_equal(String(missing.qname()), "")
    assert_equal(len(missing.sequence()), 0)
    assert_equal(len(missing.quality()), 0)
    assert_equal(len(missing.cigar()), 0)
    assert_equal(len(missing.tags()), 0)
    assert_equal(String(batch[2].sequence()), "C")
    assert_equal(String(batch[2].cigar()), "1M")
    assert_equal(batch[2].tag("NM").value().as_int(), 1)
    _check(batch[0], 0)
    with assert_raises():
        _ = batch[-1]


def test_short_windows() raises:
    for size in [1, 3, 4, 43, 64, 127, 256, 4096]:
        var data = _input(10)
        var r = BamReader(MemoryReader(member(data)), capacity=size, workers=2)
        var s = r^.batches(max_records=3)
        var n = 0
        for batch in s:
            assert_true(0 < len(batch) <= 3)
            for row in batch:
                _check(row, n)
                n += 1
        assert_equal(n, 10)
        assert_true(s.missing_eof_marker())


def test_error_order() raises:
    var data = _input(2)
    var bad = body()
    bad.append(65)
    data.extend(frame(bad))
    var s = BamReader(decoded=MemoryReader(data.copy())).decoded_batches()
    assert_equal(len(s.next_batch().value()), 2)
    with assert_raises():
        _ = s.next_batch()
    assert_true(not s.next_batch())
    var encoded = BamReader(decoded=MemoryReader(data^)).batches()
    assert_equal(len(encoded.next_batch().value()), 3)
    assert_true(not encoded.next_batch())
    var broken = _input(2)
    put(broken, 2)
    var t = BamReader(decoded=MemoryReader(broken^)).batches()
    assert_equal(len(t.next_batch().value()), 2)
    with assert_raises():
        _ = t.next_batch()


def test_consuming_reader() raises:
    var r = BamReader(ROOT + "reads.bam")
    _ = r.next_view()
    var s = r^.decoded_batches(max_records=1)
    assert_equal(s.header().reference_count(), 2)
    assert_equal(String(s.next_batch().value()[0].qname()), "missing")
    assert_equal(String(s.next_batch().value()[0].qname()), "placed")
    assert_true(not s.next_batch())
    assert_true(not s.missing_eof_marker())
    with assert_raises():
        _ = BamReader(ROOT + "reads.bam").batches(max_records=0)
    var count = 0
    for b in BamReader(ROOT + "long.bam", capacity=1).decoded_batches():
        for row in b:
            assert_equal(len(row.cigar()), 65536)
            assert_true(not row.tag("CG"))
            count += 1
    assert_equal(count, 1)


def test_extracted_pair() raises:
    from test_decoded import check_pair

    var s = BamReader(ROOT + "reads.bam").decoded_batches()
    var saved = s.next_batch()
    var record = DecodedAlignment(saved.value()[0])
    _ = s.next_batch()
    check_pair(record)


def _members(n: Int, corrupt: Bool = False, bad: Int = -1) -> List[Byte]:
    var data = member(header())
    for i in range(n):
        var row = body()
        row[32] = Byte(65 + i % 26)
        if i == bad:
            row.append(65)
        var chunk = member(frame(row))
        if corrupt and i == n - 1:
            chunk[len(chunk) - 8] ^= 1
        data.extend(chunk^)
    data.extend(member(List[Byte]()))
    return data^


def test_parallel_order_and_retention() raises:
    for workers in [1, 2, 4, 8]:
        for backend in [BgzfBackend.libdeflate, BgzfBackend.zlib]:
            var s = BamReader(
                MemoryReader(_members(200)), backend=backend, workers=workers
            ).decoded_batches(max_records=13)
            var seen = 0
            var saved = List[DecodedAlignmentBatch]()
            while case .some(var batch) = s.next_batch():
                assert_true(0 < len(batch) <= 13)
                var j = 0
                for row in batch:
                    assert_equal(
                        String(row.qname()), String(chr(65 + seen % 26))
                    )
                    assert_equal(String(batch[j].qname()), String(row.qname()))
                    seen += 1
                    j += 1
                saved.append(batch^)
            assert_equal(seen, 200)
            assert_equal(String(saved[0][0].qname()), "A")
            assert_true(not s.missing_eof_marker())


def test_parallel_splits_and_empty_members() raises:
    var raw = _input(10)
    for width in [1, 2, 3, 7, 30, 51, 67]:
        var data = List[Byte]()
        for i in range(0, len(raw), width):
            data.extend(member(List(Span(raw)[i : min(len(raw), i + width)])))
            data.extend(member(List[Byte]()))
        var s = BamReader(
            MemoryReader(data^), workers=3, capacity=2
        ).decoded_batches()
        var n = 0
        while case .some(var b) = s.next_batch():
            for row in b:
                _check(row, n)
                n += 1
        assert_equal(n, 10)
        assert_true(not s.missing_eof_marker())


def test_parallel_failure_order() raises:
    for bad in [-1, 0, 45, 98]:
        var s = BamReader(
            MemoryReader(_members(100, True, bad)), workers=4
        ).decoded_batches()
        var n = 0
        var failed = False
        try:
            while case .some(var batch) = s.next_batch():
                n += len(batch)
        except e:
            failed = True
            assert_equal(e.record_number, n + 1)
            assert_equal(e.file_position, Int64(12 + n * 38))
        assert_true(failed)
        assert_equal(n, 99 if bad < 0 else bad)
        assert_true(not s.next_batch())
        assert_true(not s.missing_eof_marker())


def test_cancel_after_break() raises:
    var data = _members(100, True)
    for _ in range(16):
        var s = BamReader(MemoryReader(data.copy()), workers=4).decoded_batches(
            max_records=1
        )
        for batch in s:
            assert_equal(String(batch[0].qname()), "A")
            break
        var resumed = s^
        var next = resumed.next_batch()
        assert_equal(String(next.value()[0].qname()), "B")
    for batch in BamReader(MemoryReader(data^), workers=4).batches():
        assert_equal(String(batch[0].qname()), "A")
        break


def test_parallel_raw() raises:
    var s = BamReader(
        decoded=MemoryReader(_input(23)), workers=4, capacity=1
    ).decoded_batches(max_records=2)
    var n = 0
    while case .some(var b) = s.next_batch():
        assert_true(0 < len(b) <= 2)
        for row in b:
            _check(row, n)
            n += 1
    assert_equal(n, 23)
    with assert_raises():
        _ = BamReader(decoded=MemoryReader(header()), workers=65)


def test_large_initial_buffer_and_truncation() raises:
    # The first pre-inflated read contains multiple internal windows.
    var raw = header()
    var record = frame(body())
    for _ in range(9000):
        raw.extend(Span(record))
    raw.append(42)
    var s = BamReader(
        decoded=MemoryReader(raw^), capacity=512 * 1024, workers=4
    ).decoded_batches()
    var count = 0
    var failed = False
    try:
        while case .some(var batch) = s.next_batch():
            count += len(batch)
    except e:
        failed = True
        assert_equal(e.record_number, 9001)
        assert_equal(e.file_position, Int64(12 + 38 * 9000))
    assert_true(failed)
    assert_equal(count, 9000)


def test_batches_after_seek() raises:
    var r = BamReader(ROOT + "reads.bam", workers=4, capacity=4)
    _ = r.next_view()
    var pos = r.tell()
    _ = r.next_view()
    r.seek(pos)
    var s = r^.batches(max_records=1)
    assert_equal(String(s.next_batch().value()[0].qname()), "missing")
    assert_equal(String(s.next_batch().value()[0].qname()), "placed")
    assert_true(not s.next_batch())


def test_grouped_view_to_batch_handoff() raises:
    for mode in [BgzfBackend.libdeflate, BgzfBackend.zlib]:
        for prefix in [0, 1, 62, 63, 64, 385, 400]:
            var r = BamReader(
                MemoryReader(_members(400)), workers=4, backend=mode, capacity=4
            )
            for i in range(prefix):
                assert_equal(
                    String(r.next_view().value().qname()),
                    String(chr(65 + i % 26)),
                )
            var s = r^.batches()
            var seen = prefix
            while case .some(var batch) = s.next_batch():
                for row in batch:
                    assert_equal(
                        String(row.qname()), String(chr(65 + seen % 26))
                    )
                    seen += 1
            assert_equal(seen, 400)
            assert_true(not s.missing_eof_marker())


def test_grouped_compressed_boundary_and_decoded_handoff() raises:
    # Each stored member occupies exactly 64 KiB including its envelope.
    # This splits records across both member and 128 KiB job boundaries.
    var raw = header()
    var record = frame(body())
    for _ in range(12000):
        raw.extend(Span(record))
    var data = List[Byte]()
    for i in range(0, len(raw), 65505):
        data.extend(member(List(Span(raw)[i : min(len(raw), i + 65505)])))
    data.extend(member(List[Byte]()))
    for backend in [BgzfBackend.libdeflate, BgzfBackend.zlib]:
        var r = BamReader(MemoryReader(data.copy()), workers=2, backend=backend)
        _ = r.next_view()
        var pos = r.tell()
        r.seek(pos)
        var s = r^.decoded_batches(max_records=73)
        var seen = 1
        while case .some(var batch) = s.next_batch():
            assert_true(0 < len(batch) <= 73)
            seen += len(batch)
        assert_equal(seen, 12000)
        assert_true(not s.missing_eof_marker())


def test_pipe_returns_decoded_batch_before_eof() raises:
    from std.ffi import external_call
    from std.pathlib import Path
    from std.sys.info import CompilationTarget
    from blazeseq import FileReader

    comptime if CompilationTarget.is_linux():
        for compressed in [False, True]:
            var fds = Array[Int32, 2](fill=-1)
            assert_equal(
                external_call["pipe", Int32](Pointer(to=fds)), Int32(0)
            )
            var data = _input(1)
            if compressed:
                data = member(data)
            var written = external_call["write", Int](
                fds[1], data.unsafe_ptr(), len(data)
            )
            assert_equal(written, len(data))
            var source = FileReader(Path("/proc/self/fd/" + String(fds[0])))
            _ = external_call["close", Int32](fds[0])
            # Leave the writer open. Refuse speculative reads before
            # invoking next_batch so a regression fails without hanging.
            if compressed:
                var s = BamReader(source^, workers=4).decoded_batches()
                assert_true(not s._prefetch)
                assert_equal(len(s.next_batch().value()), 1)
            else:
                var s = BamReader(decoded=source^, workers=4).decoded_batches()
                assert_true(not s._prefetch)
                assert_equal(len(s.next_batch().value()), 1)
            _ = external_call["close", Int32](fds[1])


def _held() raises -> List[BamBatch]:
    var data = member(header())
    for i in range(500):
        var bytes = _input(10)
        bytes[12 + 4 + 32] = Byte(65 + i % 26)
        data.extend(member(List(Span(bytes)[12:])))
    var s = BamReader(MemoryReader(data^), workers=4).batches(max_records=3)
    var kept = List[BamBatch]()
    var count = 0
    while case .some(var b) = s.next_batch():
        if count % 4 == 0 or count % 4 == 3:
            kept.append(b^)
        count += 1
    assert_equal(count, 2000)
    return kept^


def test_retention_outlives_stream() raises:
    var held = _held()
    assert_equal(len(held), 1000)
    while len(held):
        var last = held.pop()
        assert_equal(len(last), 1)
        _check(last[0], 9)
        var middle = held.pop()
        assert_equal(len(middle), 3)
        assert_equal(
            String(middle[0].qname()), String(chr(65 + (len(held) // 2) % 26))
        )
        _check(middle[2], 2)


def test_error_offsets_after_split() raises:
    for bad in [0, 1, 2, 7, 10]:
        var bytes = header()
        for i in range(11):
            var b = body()
            if i == bad:
                b.append(65)
            bytes.extend(frame(b))
        for width in [1, 5, 39, 80, 113, 333]:
            var data = List[Byte]()
            for i in range(0, len(bytes), width):
                data.extend(
                    member(List(Span(bytes)[i : min(i + width, len(bytes))]))
                )
            var s = BamReader(
                MemoryReader(data^), workers=4, capacity=2
            ).decoded_batches(max_records=2)
            var seen = 0
            var failed = False
            try:
                while case .some(var batch) = s.next_batch():
                    seen += len(batch)
            except e:
                failed = True
                assert_equal(e.file_position, Int64(12 + bad * 38))
                assert_equal(e.record_number, bad + 1)
            assert_true(failed)
            assert_equal(seen, bad)


def test_ordered_prefix_bad_following_layout() raises:
    var data = _input(2)
    var bad = body()
    bad[8] = 255
    data.extend(frame(bad))
    var s = BamReader(MemoryReader(member(data)), workers=4).batches()
    var first = s.next_batch()
    var batch = first.take()
    assert_equal(len(batch), 2)
    _check(batch[1], 1)
    with assert_raises():
        _ = s.next_batch()


def test_recycled_capacity_and_retention() raises:
    from std.sys import size_of
    from blazeseq.bam.batch import _Body, _CACHE_SLOTS

    assert_equal(size_of[_Body](), 32)
    for workers in [1, 4]:
        var s = BamReader(
            MemoryReader(_members(600)), workers=workers, capacity=12
        ).batches()
        var held = List[BamBatch]()
        for _ in range(128):
            var item = s.next_batch()
            held.append(item.take())
        for i in range(len(held)):
            assert_equal(String(held[i][0].qname()), String(chr(65 + i % 26)))
        # No reader lock or memory credit must depend on these releases.
        held.clear()
        assert_equal(len(s._cache[]._p[].items), _CACHE_SLOTS)
        var seen = 128
        while case .some(var batch) = s.next_batch():
            assert_equal(batch._window[].storage.data.capacity(), 65537)
            assert_equal(String(batch[0].qname()), String(chr(65 + seen % 26)))
            seen += 1
        assert_equal(seen, 600)
        assert_equal(len(s._cache[]._p[].items), 0)
        assert_true(s._cache[]._p[].closed)


def test_slices_and_decoded_ownership() raises:
    var parent = _saved()
    var saved = parent.slice(0, 2).slice(1, 1)
    assert_equal(
        Int(saved[0]._data.unsafe_ptr()), Int(parent[1]._data.unsafe_ptr())
    )
    assert_equal(len(saved.slice(1, 0)), 0)
    with assert_raises():
        _ = saved.slice(-1, 1)
    with assert_raises():
        _ = saved.slice(0, -1)
    with assert_raises():
        _ = saved.slice(1, 1)
    var decoded = saved.decode()
    var copy = DecodedAlignmentBatch()
    copy.append(decoded[0])
    var record = decoded[0].to_record()
    decoded.clear()
    assert_equal(len(decoded), 0)
    for _ in decoded:
        raise Error("Unexpected row after clear")
    copy.append(record)
    record.set_sequence("AA")
    with assert_raises():
        copy.append(record)
    assert_equal(len(copy), 2)
    _check(copy[0], 1)
    _check(copy[1], 1)
    parent.decode_into(copy)
    _check(copy[0], 0)
    _check(copy[1], 1)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
