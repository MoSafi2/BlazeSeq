from blazeseq.fastq import FastqReader
from blazeseq.io import ByteSink, MemoryReader, Reader
from std.testing import assert_equal, assert_true, TestSuite


def test_resume() raises:
    for size in range(1, 45):
        var reader = FastqReader[MemoryReader](
            MemoryReader("@a\nTT\n+\n##\n@b\r\nACGT\r\n+\r\nIIII"),
            capacity=size,
        )
        var first = reader.src.scan().value()
        assert_equal(first.record_end, 10)
        _ = reader.src.reader.consume(11)
        var second = reader.src.scan().value()
        assert_equal(second.record_end, 17)


def test_large_batch_retention() raises:
    var row = String("@a\nAC\n+\nII\n")
    var reader = FastqReader(MemoryReader(row * 8193), batch_size=8192)
    var first = reader.next_batch()
    var last = reader.next_batch(Int.max)
    assert_equal(len(first.value()), 8192)
    assert_equal(len(last.value()), 1)
    assert_equal(String(first.value().get_ref(8191).sequence()), String("AC"))
    assert_equal(Bool(reader.next_batch()), False)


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


from blazeseq.CONSTS import simd_width
from blazeseq.fastq.quality_schema import _parse_schema
from blazeseq.fastq import FastqRecord, Validator
from blazeseq.errors import FastxErrorCode


def test_inclusive_quality() raises:
    for name in [
        "generic",
        "sanger",
        "solexa",
        "illumina_1.3",
        "illumina_1.5",
        "illumina_1.8",
    ]:
        var schema = _parse_schema(name)
        var validator = Validator(False, True, schema)
        for size in [
            simd_width - 1,
            simd_width,
            simd_width + 1,
            2 * simd_width,
        ]:
            for code in [
                schema.LOWER - 1,
                schema.LOWER,
                schema.UPPER,
                schema.UPPER + 1,
            ]:
                var seq = String("")
                var quality = String("")
                for _ in range(size):
                    seq += "A"
                    quality += chr(Int(code))
                var valid = schema.LOWER <= code and code <= schema.UPPER
                var owned = FastqRecord("x", seq, quality, schema)
                assert_equal(
                    validator._validate(owned) == FastxErrorCode.OK, valid
                )
                var reader = FastqReader[MemoryReader, check_quality=True](
                    MemoryReader("@x\n" + seq + "\n+\n" + quality + "\n"), name
                )
                var success = False
                try:
                    success = Bool(reader.next_view())
                except e:
                    assert_equal(e.record_number, 1)
                assert_equal(success, valid)


def test_packed() raises:
    var s = "@x\nAT\n+\nII\n"
    var reader = FastqReader(MemoryReader(s + s + s + s))
    var opt = reader.next_record()
    var owned = opt.take()
    var other = owned.copy()
    var addr = Int(owned.id().as_bytes().unsafe_ptr())
    assert_true(addr != Int(other.id().as_bytes().unsafe_ptr()))
    assert_true(reader.read_into(owned))
    assert_equal(addr, Int(owned.id().as_bytes().unsafe_ptr()))
    var moved = owned^
    assert_equal(addr, Int(moved.id().as_bytes().unsafe_ptr()))
    var count = 0
    for row in reader.records():
        assert_equal(row, other)
        count += 1
    assert_equal(count, 2)
    assert_true(not reader.read_into(moved))
    assert_equal(String(moved.sequence()), "AT")


from blazeseq.fastq import FastqBatch
from std.testing import assert_raises


def test_batch_columns() raises:
    var batch = FastqBatch(capacity=0)
    for i in range(17):
        batch.add(FastqRecord(String(i), "AT", "II"))
    assert_equal(len(batch._ends.a), 32)
    assert_equal(len(batch._sequence_bytes.a), 64)
    assert_equal(String(batch.get_ref(16).id()), "16")
    with assert_raises(contains="length"):
        batch.add(FastqRecord("invalid", "AT", "!"))
    with assert_raises(contains="offset"):
        batch.add(FastqRecord("x", "AT", "II", _parse_schema("solexa")))
    assert_equal(len(batch), 17)
    assert_equal(len(batch._sequence_bytes.a), 64)
    assert_equal(String(batch.get_record(0).sequence()), "AT")
    batch.clear()
    assert_equal(batch.seq_len(), 0)
    assert_equal(len(batch._ends.a), 32)
    with assert_raises(contains="allocation"):
        _ = FastqBatch(capacity=Int.max)


def test_batch_prefix() raises:
    var s = String("")
    for _ in range(500):
        s += "@x\nAT\n+\nII\n"
    for limit in [500, 501]:
        var batch = FastqBatch(capacity=1)
        batch.add(FastqRecord("old", "A", "I"))
        var reader = FastqReader(MemoryReader(s + "!bad\nA\n+\nI\n"), "solexa")
        if limit == 500:
            assert_true(reader.read_into(batch, 500))
        var failed = 0
        try:
            _ = reader.read_into(batch, limit)
        except e:
            failed = e.record_number
        assert_equal(failed, 501)
        assert_equal(len(batch), 500)
        assert_equal(batch.quality_offset(), 64)
        assert_equal(batch._ends[499], 1000)
        assert_equal(batch._id_ends[499], 500)
        assert_equal(String(batch.get_ref(499).id()), "x")

    var clean = FastqReader(MemoryReader(s), batch_size=333)
    var dst = FastqBatch(capacity=1024)
    assert_true(clean.read_into(dst))
    assert_equal(len(dst), 333)
    assert_true(clean.read_into(dst))
    assert_true(not clean.read_into(dst))
    assert_equal(len(dst), 167)
    var loops = FastqReader(MemoryReader(s))
    var n = 0
    for b in loops.batches(400):
        n += len(b)
    assert_equal(n, 500)


def test_small_owned_reservation() raises:
    var data = "@a\nC\n+\nI\n"
    var reader = FastqReader(MemoryReader(data + data + data))
    var result = reader.next_batch(2)
    var batch = result.take()
    assert_equal(len(batch._ends.a), 2)
    assert_equal(len(batch._id_bytes.a), 128)
    assert_equal(len(batch._sequence_bytes.a), 320)
    assert_equal(len(batch), 2)
    var reusable = FastqBatch(capacity=19)
    assert_true(reader.read_into(reusable, 2))
    assert_equal(len(reusable._ends.a), 19)
    assert_equal(len(reusable), 1)


def test_grouped_mask_edges() raises:
    for size in range(1, 135):
        var id = String("x") * size
        var seq = String("A") * (136 - size)
        var row = "@" + id + "\n" + seq + "\n+" + id + "\n" + seq + "\n"
        var reader = FastqReader(MemoryReader(row + row), capacity=421)
        var n = 0
        while case .some(view) = reader.next_view():
            assert_equal(String(view.id()), id)
            assert_equal(String(view.sequence()), seq)
            assert_equal(String(view.quality()), seq)
            n += 1
        assert_equal(n, 2)


def test_lazy_fields() raises:
    # Vary CRLF independently, including a missing final newline. The same
    # normalized length must work for either order of field access.
    for seq_end in ["\n", "\r\n"]:
        for qual_end in ["\n", "\r\n", ""]:
            var input = (
                "@  sample  \r\nAC" + seq_end + "+  sample  \r\nAB" + qual_end
            )
            var reader = FastqReader[
                MemoryReader, check_ascii=True, check_quality=True
            ](MemoryReader(input), schema="solexa", capacity=4)
            var view = reader.next_view().value()
            assert_equal(len(view), 2)
            assert_equal(String(view.quality()), "AB")
            assert_equal(String(view.id()), "sample")
            assert_equal(String(view.sequence()), "AC")
            assert_equal(view.byte_len(), 16)
            assert_equal(view.phred_scores()[1], 4)
            assert_equal(view.phred_scores(33)[0], 32)
            assert_equal(String(view), "@sample\nAC\n+\nAB\n")
            var owned = FastqRecord(view)
            var batch = FastqBatch(capacity=0, quality_offset=64)
            batch.add(view)
            assert_true(not reader.next_view())
            assert_equal(String(owned.id()), "sample")
            assert_equal(String(batch.get_ref(0).sequence()), "AC")
            assert_equal(String(batch.get_ref(0).quality()), "AB")


def test_independent_view_fields() raises:
    from blazeseq import FastqView

    var name = String("  untouched ")
    var seq = String("ACT")
    var qual = String("IJ")
    var row = FastqView[
        origin=origin_of(
            name.as_bytes()[0], seq.as_bytes()[0], qual.as_bytes()[0]
        )
    ](name.as_bytes(), seq.as_bytes(), qual.as_bytes(), 64)
    assert_equal(String(row.id()), name)
    assert_equal(len(row), 3)
    assert_equal(row.byte_len(), name.byte_length() + 11)
    assert_equal(String(row.quality()), qual)
    assert_equal(len(row.phred_scores()), 2)
    var batch = FastqBatch(quality_offset=64)
    with assert_raises(contains="length"):
        batch.add(row)
    assert_equal(len(batch), 0)


def test_exact_capacity_eof() raises:
    var row = "@a\nTT\n+\n##"
    var fixed = FastqReader(MemoryReader(row), capacity=10, max_capacity=10)
    assert_equal(String(fixed.next_view().value().quality()), "##")
    assert_true(not fixed.next_view())
    var growing = FastqReader[MemoryReader](
        MemoryReader(row), capacity=5, max_capacity=10
    )
    assert_equal(len(growing.next_view().value()), 2)
    assert_true(not growing.next_view())
    var file = FastqReader(
        "tests/test_data/fastq_parser/exact_eof.fastq",
        capacity=10,
        max_capacity=10,
    )
    assert_equal(String(file.next_view().value().sequence()), "TT")
    assert_true(not file.next_view())
    var compacted = FastqReader(
        MemoryReader("@b\nA\n+\nI\n" + row), capacity=10, max_capacity=10
    )
    assert_equal(len(compacted.next_view().value()), 1)
    assert_equal(String(compacted.next_view().value().quality()), "##")
    assert_true(not compacted.next_view())


def test_over_capacity_is_terminal() raises:
    var reader = FastqReader(
        MemoryReader("@a\nTT\n+\n###"), capacity=10, max_capacity=10
    )
    with assert_raises(contains="exceeds maximum buffer capacity"):
        _ = reader.next_view()
    with assert_raises(contains="earlier failure"):
        _ = reader.next_view()
    var capped = FastqReader[MemoryReader](
        MemoryReader("@a\nTT\n+\n##\n"), capacity=5, max_capacity=10
    )
    with assert_raises(contains="exceeds maximum buffer capacity"):
        _ = capped.next_view()
    var short = FastqReader(MemoryReader("@a\nTT\n+\n#"), capacity=9)
    with assert_raises(contains="do not match in length"):
        _ = short.next_view()


@fieldwise_init
struct _FailAtLimit(Reader):
    comptime requires_init = False
    var started: Bool

    def read_into(mut self, mut dst: Some[ByteSink]) raises:
        if self.started:
            raise Error("probe failed")
        dst.extend(String("@a\nTT\n+\n##").as_bytes())
        self.started = True


def test_exact_capacity_io_failure() raises:
    var reader = FastqReader(_FailAtLimit(False), capacity=10, max_capacity=10)
    with assert_raises(contains="probe failed"):
        _ = reader.next_record()
    with assert_raises(contains="earlier failure"):
        _ = reader.next_record()


def test_solexa_roundtrip_and_reuse() raises:
    from blazeseq.fastq.quality_schema import solexa_schema

    var raw = String("@r\nACGT\n+\n;@AJ\n")
    var reader = FastqReader(MemoryReader(raw * 2), schema="solexa")
    var dst = FastqRecord()
    assert_true(reader.read_into(dst))
    assert_equal(String(dst), raw)
    var expected: List[Byte] = [1, 3, 4, 10]
    assert_equal(dst.phred_scores(), expected)
    var batch = FastqBatch()
    assert_true(reader.read_into(batch))
    assert_equal(batch.get_ref(0).phred_scores(), expected)
    assert_equal(batch.get_record(0).phred_scores(), expected)
    var illumina = FastqReader(
        MemoryReader(String("@r\nA\n+\n@\n")), schema="illumina_1.3"
    )
    var row = illumina.next_view().value()
    assert_equal(row.phred_scores()[0], 0)
    with assert_raises(contains="encoding mismatch"):
        batch.add(row)
    assert_equal(len(batch), 1)
    var owned = FastqRecord("r", "ACGT", ";@AJ", solexa_schema)
    assert_equal(owned.phred_scores(), expected)
    with assert_raises(contains="below Phred offset"):
        _ = owned.phred_scores(64)
    var bad = FastqRecord("bad", "A", "!", solexa_schema)
    with assert_raises(contains="Invalid Solexa"):
        _ = bad.phred_scores()


def test_checked_batch_cursor_and_rows() raises:
    var r = FastqReader(
        MemoryReader("@a\nAC\n+\nII\n@b\nG\n+\nI\n@c\nT\n+\nI\n")
    )
    var batches = r.batches(max_records=2)
    var first = batches.next_batch()
    var batch = first.take()
    assert_equal(String(batch[1].id()), "b")
    var names = String()
    for row in batch:
        names += row.id()
    assert_equal(names, "ab")
    with assert_raises():
        _ = batch[2]
    with assert_raises():
        _ = batch[-1]
    assert_true(batches.read_into(batch))
    assert_true(not batches.read_into(batch))
    assert_equal(String(batch[0].id()), "c")
    assert_equal(len(batch), 1)


def test_checked_batch_cursor_error() raises:
    var reader = FastqReader(MemoryReader("@a\nA\n+\nI\n!bad\n"))
    var batches = reader.batches()
    with assert_raises():
        _ = batches.next_batch()


def test_batch_offset_diagnostic_and_recovery() raises:
    from blazeseq.fastq.quality_schema import illumina_1_3_schema

    var read = FastqRecord("r", "AC", "@A", illumina_1_3_schema)
    var batch = FastqBatch()
    with assert_raises(contains="Batch expects 33, read uses 64"):
        batch.add(read)
    assert_equal(len(batch), 0)
    var matching = FastqBatch(quality_offset=64)
    matching.add(read)
    assert_equal(matching.get_record(0).phred_scores(), read.phred_scores())
