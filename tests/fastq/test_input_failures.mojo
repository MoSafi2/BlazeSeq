"""A failed source read cannot publish bytes to a reusable FASTQ batch."""

from blazeseq.fastq import FastqBatch, FastqReader, FastqRecord, PairedFastqReader, PairError
from blazeseq.io.readers import _FileReader
from blazeseq.io import ByteSink, GzipDecoder, BytesIO, Readable
from std.pathlib import Path
from std.testing import TestSuite, assert_equal, assert_raises, assert_true


def _members(truncated: Bool) raises -> GzipDecoder[BytesIO]:
    # Each member decodes to three rows. Keep the first member intact.
    var file = _FileReader(Path("tests/test_data/inflate/reads"))
    var data = file.read_bytes()
    var second = data.copy()
    if truncated:
        data.extend(Span(second)[: len(second) - 4])
    else:
        second[len(second) - 8] ^= 1  # CRC, before the uncompressed size.
        data.extend(second^)
    return GzipDecoder(BytesIO(data^))


def test_late_gzip_failure() raises:
    for truncated in [False, True]:
        # A large destination lets zlib detect the CRC failure in the
        # same call that produces the second member's bytes. A truncated
        # trailer is detected on the following call, after publication.
        var expected = 6 if truncated else 3
        var reader = FastqReader(_members(truncated), schema="solexa")
        var batch = FastqBatch(capacity=1)
        batch.add(FastqRecord("old", "A", "I"))
        var failed = False
        try:
            _ = reader.read_into(batch)
        except e:
            assert_equal(e.record_number, expected + 1)
            assert_equal(e.line_number, expected * 4 + 1)
            failed = True
        assert_true(failed)
        assert_equal(len(batch), expected)
        assert_equal(batch.quality_offset(), 64)
        assert_equal(batch.seq_len(), expected * 2)
        for i in range(expected):
            var row = batch.get_ref(i)
            assert_equal(String(row.id()), "a")
            assert_equal(String(row.sequence()), "AC")
            assert_equal(String(row.quality()), "II")
        with assert_raises(contains="earlier failure"):
            _ = reader.read_into(batch)
        assert_equal(len(batch), expected)


def test_late_gzip_at_batch_boundary() raises:
    var reader = FastqReader(_members(False))
    var batch = FastqBatch(capacity=1)
    assert_true(reader.read_into(batch, 3))
    with assert_raises(contains="Invalid gzip"):
        _ = reader.read_into(batch)
    assert_equal(len(batch), 3)
    assert_equal(String(batch.get_ref(2).id()), "a")


def test_pair_read_error_precedes_mismatch() raises:
    var pair = PairedFastqReader(
        BytesIO("@a\nAC\n+\nII\n" * 3), _members(False)
    )
    with assert_raises(contains="at pair 4 (R2)"):
        with pair as pairs:
            for a, b in pairs:
                _ = len(a) + len(b)
    # Direct advancement must replay the original typed failure.
    try:
        _ = pair.next_view()
    except e:
        assert_equal(e.kind, PairError.READ)
        assert_equal(e.side, 2)
        assert_equal(e.number, 4)
        return
    raise Error("Missing R2 failure")


@fieldwise_init
struct _FaultingSource(Readable):
    comptime requires_init = False
    var started: Bool

    def read_into(mut self, mut dst: Some[ByteSink]) raises:
        if self.started:
            dst.append(65)
            raise Error("injected partial write")
        dst.extend(String("@a\nAC\n+\nII\n@b\n").as_bytes())
        self.started = True


def test_source_failure_mid_record() raises:
    var reader = FastqReader(_FaultingSource(False))
    var batch = FastqBatch(capacity=0)
    with assert_raises(contains="injected partial write"):
        _ = reader.read_into(batch)
    assert_equal(len(batch), 1)
    assert_equal(String(batch.get_ref(0).id()), "a")


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()


def test_crc_keeps_previously_published_rows() raises:
    # Each destination fits exactly one row. The second member can publish
    # rows before its trailer is checked. Never commit a partial row.
    var reader = FastqReader(_members(False), capacity=11)
    var batch = FastqBatch(capacity=0)
    var failed = False
    try:
        _ = reader.read_into(batch)
    except e:
        assert_equal(e.record_number, len(batch) + 1)
        failed = True
    assert_true(failed)
    assert_true(3 <= len(batch) <= 6)
    assert_equal(batch.seq_len(), 2 * len(batch))
    for i in range(len(batch)):
        assert_equal(String(batch.get_ref(i).quality()), "II")
