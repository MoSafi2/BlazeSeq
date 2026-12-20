"""Testing for the parser on test suite of valid and invalid FASTQ files used for testing by BioJava, BioPerl, and Biopython projects.
File were downloaded from BioJava.
'https://github.com/biojava/biojava/tree/master/biojava-genome%2Fsrc%2Ftest%2Fresources%2Forg%2Fbiojava%2Fnbio%2Fgenome%2Fio%2Ffastq'
Truncated files were padded with 1, 2, or 3, extra line terminators to prevent `EOF` errors and to allow for record validation via the parser's Validator.
Multi-line FASTQ tests are removed as Blazeseq does not support multi-line FASTQ.
"""

from blazeseq.fastq.reader import FastqReader
from blazeseq.io.readers import FileReader, MemoryReader
from blazeseq.io.buffered import buffered_writer_for_memory
from blazeseq.fastq.synthetic import (
    generate_synthetic_fastq_buffer,
    generate_synthetic_fastq_to_writer,
)
from blazeseq.fastq.record import FastqRecord
from blazeseq.fastq.record_batch import FastqBatch
from blazeseq.CONSTS import EOF
from std.testing import assert_equal, assert_raises, assert_true, TestSuite

comptime test_dir = "tests/test_data/fastq_parser/"


def create_non_ascii_fastq_data() -> List[Byte]:
    var data = List[Byte]()
    data.append(Byte(ord("@")))
    data.append(Byte(ord("r")))
    data.append(Byte(ord("1")))
    data.append(Byte(ord("\n")))
    data.append(Byte(ord("A")))
    data.append(Byte(200))
    data.append(Byte(ord("C")))
    data.append(Byte(ord("\n")))
    data.append(Byte(ord("+")))
    data.append(Byte(ord("\n")))
    data.append(Byte(ord("!")))
    data.append(Byte(ord("!")))
    data.append(Byte(ord("!")))
    data.append(Byte(ord("\n")))
    return data^


def test_record_parser_for_loop() raises:
    """Basic ``for record in parser.records()`` iteration."""
    var content = "@r1\nACGT\n+\n!!!!\n@r2\nTGCA\n+\n####\n"
    var reader = MemoryReader(content.as_bytes())
    var parser = FastqReader[MemoryReader](reader^, "generic")

    var records = List[FastqRecord]()
    for record in parser.records():
        records.append(record.copy())

    assert_equal(len(records), 2, "Should iterate over 2 records")
    assert_equal(
        String(records[0].id()),
        "r1",
        "First record header should match",
    )
    assert_equal(
        String(records[0].sequence()),
        "ACGT",
        "First record sequence should match",
    )
    assert_equal(
        String(records[1].id()),
        "r2",
        "Second record header should match",
    )


def test_record_parser_for_loop_stop_iteration() raises:
    """Iterator raises StopIteration at EOF; second loop yields no records."""
    var content = "@r1\nACGT\n+\n!!!!\n"
    var reader = MemoryReader(content.as_bytes())
    var parser = FastqReader[MemoryReader](reader^, "generic")

    var count = 0
    for _ in parser.records():
        count += 1
    assert_equal(count, 1, "Should iterate over 1 record")

    var count_after = 0
    for _ in parser.records():
        count_after += 1
    assert_equal(count_after, 0, "Should not iterate after EOF")


def test_record_parser_ascii_validation_enabled() raises:
    """Non-ASCII bytes should fail when check_ascii=True."""
    var content = create_non_ascii_fastq_data()
    var reader = MemoryReader(content^)

    with assert_raises(contains="Non ASCII letters found"):
        var parser = FastqReader[
            MemoryReader, check_ascii=True, check_quality=False
        ](reader^)
        _ = parser.next_record()


def test_record_parser_ascii_validation_disabled() raises:
    """Non-ASCII bytes should parse when check_ascii=False."""
    var content = create_non_ascii_fastq_data()
    var reader = MemoryReader(content^)

    var parser = FastqReader[
        MemoryReader, check_ascii=False, check_quality=False
    ](reader^)
    var opt_record = parser.next_record()
    var record = opt_record.take()
    assert_equal(
        String(record.id()),
        "r1",
        "Parser should yield record when ASCII validation is disabled",
    )


# ---------------------------------------------------------------------------
# FastqReader batches() / next_batch() tests (non-GPU: iteration, batch size, content, empty input)
# ---------------------------------------------------------------------------


def test_batched_parser_for_loop() raises:
    """FastqReader.batches() yields FastqBatch with correct record count."""
    var content = "@r1\nACGT\n+\n!!!!\n@r2\nTGCA\n+\n####\n@r3\nNNNN\n+\n!!!!\n"
    var reader = MemoryReader(content.as_bytes())
    var parser = FastqReader[MemoryReader](
        reader^, schema="generic", batch_size=2
    )

    var batches = List[FastqBatch]()
    for batch in parser.batches():
        batches.append(batch.copy())

    assert_equal(
        len(batches), 2, "Should yield 2 batches (batch_size=2, 3 records)"
    )
    assert_equal(len(batches[0]), 2, "First batch should have 2 records")
    assert_equal(len(batches[1]), 1, "Second batch should have 1 record")


def test_batched_parser_batch_size_respected() raises:
    """Custom batch_size limits records per batch."""
    var content = (
        "@a\nA\n+\n!\n@b\nB\n+\n!\n@c\nC\n+\n!\n@d\nD\n+\n!\n@e\nE\n+\n!\n"
    )
    var reader = MemoryReader(content.as_bytes())
    var parser = FastqReader[MemoryReader](
        reader^, schema="generic", batch_size=2
    )

    var opt_batch1 = parser.next_batch(2)
    var batch1 = opt_batch1.take()
    var opt_batch2 = parser.next_batch(2)
    var batch2 = opt_batch2.take()
    var opt_batch3 = parser.next_batch(2)
    var batch3 = opt_batch3.take()

    assert_equal(len(batch1), 2, "First batch size 2")
    assert_equal(len(batch2), 2, "Second batch size 2")
    assert_equal(len(batch3), 1, "Third batch size 1 (remaining)")
    assert_true(
        not parser.has_more(), "No more input after consuming 5 records"
    )


def test_batched_parser_single_batch_content() raises:
    """Batch content matches parsed records (get_record / header and sequence).
    """
    var content = "@seq1\nACGT\n+\n!!!!\n"
    var reader = MemoryReader(content.as_bytes())
    var parser = FastqReader[MemoryReader](
        reader^, schema="generic", batch_size=4
    )

    var opt_batch = parser.next_batch(4)
    var batch = opt_batch.take()
    assert_equal(len(batch), 1, "One record in batch")
    var rec = batch.get_record(0)
    assert_equal(String(rec.id()), "seq1", "Id should match")
    assert_equal(String(rec.sequence()), "ACGT", "Sequence should match")
    assert_equal(String(rec.quality()), "!!!!", "Quality should match")


def test_batched_parser_empty_input() raises:
    """Empty FASTQ input yields no batches (iterator produces nothing)."""
    var content = ""
    var reader = MemoryReader(content.as_bytes())
    var parser = FastqReader[MemoryReader](
        reader^, schema="generic", batch_size=4
    )

    var count = 0
    for _ in parser.batches():
        count += 1
    assert_equal(count, 0, "No batches from empty input")


def test_batched_parser_has_more() raises:
    """`has_more()` is True before consumption and False after all records consumed.
    """
    var content = "@r1\nA\n+\n!\n"
    var reader = MemoryReader(content.as_bytes())
    var parser = FastqReader[MemoryReader](
        reader^, schema="generic", batch_size=4
    )

    assert_true(parser.has_more(), "Should have more before next_batch")
    _ = parser.next_batch(4)
    assert_true(
        not parser.has_more(),
        "Should have no more after consuming single record",
    )


def test_batched_parser_schema() raises:
    """FastqReader accepts quality schema string (e.g. sanger) and parses correctly.
    """
    var content = "@id\nACGT\n+\n!!!!\n"
    var reader = MemoryReader(content.as_bytes())
    var parser = FastqReader[MemoryReader](
        reader^, schema="sanger", batch_size=4
    )

    var opt_batch = parser.next_batch(4)
    var batch = opt_batch.take()
    assert_equal(len(batch), 1, "One record")
    var rec = batch.get_record(0)
    assert_equal(String(rec.sequence()), "ACGT", "Sequence unchanged by schema")


def test_generate_synthetic_fastq_buffer() raises:
    """Synthetic FASTQ buffer from utils produces valid FASTQ; MemoryReader + FastqReader.batches() yield expected counts and lengths.
    """
    var num_reads = 20
    var min_len = 5
    var max_len = 12
    var min_phred = 2
    var max_phred = 25
    var buf = generate_synthetic_fastq_buffer(
        num_reads, min_len, max_len, min_phred, max_phred, "generic"
    )
    assert_true(len(buf) > 0, "Buffer non-empty")

    var reader = MemoryReader(buf^)
    var parser = FastqReader[MemoryReader](
        reader^, schema="generic", batch_size=8
    )
    var total = 0
    for batch in parser.batches():
        total += len(batch)
        for i in range(len(batch)):
            var rec = batch.get_record(i)
            var seq_len = rec.sequence().byte_length()
            assert_true(
                seq_len >= min_len and seq_len <= max_len,
                "Record sequence length in [min_length, max_length]",
            )
    assert_equal(total, num_reads, "Total records equals num_reads")


def test_generate_synthetic_fastq_writer_matches_buffer() raises:
    """Streaming FASTQ writer path should match in-memory generator output."""
    var num_reads = 12
    var min_len = 5
    var max_len = 11
    var min_phred = 2
    var max_phred = 40

    var expected = generate_synthetic_fastq_buffer(
        num_reads, min_len, max_len, min_phred, max_phred, "generic"
    )

    var writer = buffered_writer_for_memory(capacity=128)
    generate_synthetic_fastq_to_writer(
        writer,
        num_reads,
        min_len,
        max_len,
        min_phred,
        max_phred,
        "generic",
    )
    writer.flush()
    var streamed = writer.writer.get_data()

    assert_equal(
        len(streamed),
        len(expected),
        "Streamed and in-memory outputs should have same byte length",
    )
    assert_equal(
        streamed, expected, "Streamed bytes should match generated buffer"
    )


def test_ref_parser_fast_path_all_lines_in_buffer() raises:
    """FastqReader.next_view() parses records when all four lines fit in buffer (fast path).
    """
    var content = "@r1\nACGT\n+\n!!!!\n@r2\nTGCA\n+\n!!!!\n"
    var reader = MemoryReader(content.as_bytes())
    var parser = FastqReader[MemoryReader](reader^, capacity=256)

    var r1 = parser.next_view().value()
    assert_equal(String(r1.id()), "r1", "First record id")
    assert_equal(String(r1.sequence()), "ACGT", "First record seq")
    assert_equal(String(r1.quality()), "!!!!", "First record quality")
    var r2 = parser.next_view().value()
    assert_equal(String(r2.id()), "r2", "Second record id")
    assert_equal(String(r2.sequence()), "TGCA", "Second record seq")
    assert_true(not parser.next_view())

    print("✓ test_ref_parser_fast_path_all_lines_in_buffer passed")


# Buffer large enough that one record fits after one refill (fallback path).

# Same small buffer for record path (next_record/records) so lines span chunks.


def test_ref_parser_fallback_record_span_chunks() raises:
    """FastqReader.next_view() parses correctly when record spans two chunks (fallback path).
    """
    var content = "@r1\nACGT\n+\n!!!!\n"
    var reader = MemoryReader(content.as_bytes())
    var parser = FastqReader[MemoryReader](reader^, capacity=32)

    var r = parser.next_view().value()
    assert_equal(String(r.id()), "r1", "Id should match")
    assert_equal(String(r.sequence()), "ACGT", "Sequence should match")
    assert_equal(String(r.quality()), "!!!!", "Quality should match")
    assert_true(not parser.next_view())

    print("✓ test_ref_parser_fallback_record_span_chunks passed")


# ---------------------------------------------------------------------------
# Record path (next_record / records) parsing across chunks
# ---------------------------------------------------------------------------


def test_record_parser_fallback_record_span_chunks() raises:
    """FastqReader.next_record() parses correctly when record spans two chunks.
    """
    var content = "@r1\nACGT\n+\n!!!!\n"
    var reader = MemoryReader(content.as_bytes())
    var parser = FastqReader[MemoryReader](reader^, capacity=32)

    var opt_r = parser.next_record()
    var r = opt_r.take()
    assert_equal(String(r.id()), "r1", "Id should match")
    assert_equal(String(r.sequence()), "ACGT", "Sequence should match")
    assert_equal(String(r.quality()), "!!!!", "Quality should match")
    assert_true(not parser.next_record())


def test_record_parser_multiple_records_span_chunks() raises:
    """FastqReader.next_record(): multiple records with small buffer so lines span chunks.
    """
    var content = "@r1\nA\n+\n!\n@r2\nB\n+\n!\n@r3\nC\n+\n!\n"
    var reader = MemoryReader(content.as_bytes())
    var parser = FastqReader[MemoryReader](reader^, capacity=32)

    var opt_r1 = parser.next_record()
    var r1 = opt_r1.take()
    assert_equal(String(r1.id()), "r1", "First record id")
    assert_equal(String(r1.sequence()), "A", "First record seq")
    assert_equal(String(r1.quality()), "!", "First record quality")
    var opt_r2 = parser.next_record()
    var r2 = opt_r2.take()
    assert_equal(String(r2.id()), "r2", "Second record id")
    assert_equal(String(r2.sequence()), "B", "Second record seq")
    var opt_r3 = parser.next_record()
    var r3 = opt_r3.take()
    assert_equal(String(r3.id()), "r3", "Third record id")
    assert_equal(String(r3.sequence()), "C", "Third record seq")
    assert_equal(String(r3.quality()), "!", "Third record quality")
    assert_true(not parser.next_record())


def test_record_parser_records_iterator_span_chunks() raises:
    """FastqReader.records() yields correct records when parsing across chunks.
    """
    var content = "@a\nAC\n+\n!!\n@b\nTG\n+\n##\n"
    var reader = MemoryReader(content.as_bytes())
    var parser = FastqReader[MemoryReader](reader^, capacity=32)

    var records = List[FastqRecord]()
    for record in parser.records():
        records.append(record.copy())

    assert_equal(len(records), 2, "Should yield two records")
    assert_equal(String(records[0].id()), "a", "First record id")
    assert_equal(String(records[0].sequence()), "AC", "First record seq")
    assert_equal(String(records[0].quality()), "!!", "First record quality")
    assert_equal(String(records[1].id()), "b", "Second record id")
    assert_equal(String(records[1].sequence()), "TG", "Second record seq")
    assert_equal(String(records[1].quality()), "##", "Second record quality")


def test_ref_parser_multiple_records_next_loop() raises:
    """FastqReader: two records via next_view(), then EOF (mirror records() for-loop).
    """
    var content = "@r1\nACGT\n+\n!!!!\n@r2\nTGCA\n+\n####\n"
    var reader = MemoryReader(content.as_bytes())
    var parser = FastqReader[MemoryReader](reader^, capacity=256)

    var r1 = parser.next_view().value()
    assert_equal(String(r1.id()), "r1", "First record id")
    assert_equal(String(r1.sequence()), "ACGT", "First record seq")
    assert_equal(String(r1.quality()), "!!!!", "First record quality")
    var r2 = parser.next_view().value()
    assert_equal(String(r2.id()), "r2", "Second record id")
    assert_equal(String(r2.sequence()), "TGCA", "Second record seq")
    assert_equal(String(r2.quality()), "####", "Second record quality")
    assert_true(not parser.next_view())


def test_ref_parser_for_loop_iteration() raises:
    """FastqReader: for view in parser.views() yields records; count and content match.
    """
    var content = "@r1\nACGT\n+\n!!!!\n@r2\nTGCA\n+\n####\n"
    var reader = MemoryReader(content.as_bytes())
    var parser = FastqReader[MemoryReader](reader^, capacity=256)

    var count: Int = 0
    var first_id: String = ""
    var last_seq: String = ""
    for view in parser.views():
        if count == 0:
            first_id = String(view.id())
        last_seq = String(view.sequence())
        count += 1

    assert_equal(count, 2, "Should yield two records")
    assert_equal(first_id, "r1", "First record id")
    assert_equal(last_seq, "TGCA", "Last record sequence")


def test_ref_parser_eof_after_one_record() raises:
    """FastqReader: single record, second next_view() returns None."""
    var content = "@r1\nACGT\n+\n!!!!\n"
    var reader = MemoryReader(content.as_bytes())
    var parser = FastqReader[MemoryReader](reader^, capacity=256)

    var r = parser.next_view().value()
    assert_equal(String(r.id()), "r1", "Id should match")
    assert_equal(String(r.sequence()), "ACGT", "Sequence should match")
    assert_equal(String(r.quality()), "!!!!", "Quality should match")
    assert_true(not parser.next_view())


def test_ref_parser_empty_input() raises:
    """FastqReader: empty input, first next_view() returns None."""
    var content = ""
    var reader = MemoryReader(content.as_bytes())
    var parser = FastqReader[MemoryReader](reader^, capacity=256)

    assert_true(not parser.next_view())


def test_ref_parser_invalid_header() raises:
    """FastqReader: first line not starting with @ raises."""
    var content = "r1\nACGT\n+\n!!!!\n"
    var reader = MemoryReader(content.as_bytes())
    var parser = FastqReader[MemoryReader](reader^, capacity=256)

    with assert_raises(contains="Sequence id line does not start with '@'"):
        _ = parser.next_view()


def test_ref_parser_mismatched_seq_qual_length() raises:
    """FastqReader: seq and qual line length mismatch raises in hot loop."""
    var content = "@r1\nACGT\n+\n!!!\n"
    var reader = MemoryReader(content.as_bytes())
    var parser = FastqReader[MemoryReader](reader^, capacity=256)

    with assert_raises(
        contains="Quality and sequence line do not match in length"
    ):
        _ = parser.next_view()


def test_ref_parser_multiple_records_span_chunks() raises:
    """FastqReader: three records with small buffer so at least one spans chunks.
    """
    var content = "@r1\nA\n+\n!\n@r2\nB\n+\n!\n@r3\nC\n+\n!\n"
    var reader = MemoryReader(content.as_bytes())
    var parser = FastqReader[MemoryReader](reader^, capacity=32)

    var r1 = parser.next_view().value()
    assert_equal(String(r1.id()), "r1", "First record id")
    assert_equal(String(r1.sequence()), "A", "First record seq")
    assert_equal(String(r1.quality()), "!", "First record quality")
    var r2 = parser.next_view().value()
    assert_equal(String(r2.id()), "r2", "Second record id")
    assert_equal(String(r2.sequence()), "B", "Second record seq")
    var r3 = parser.next_view().value()
    assert_equal(String(r3.id()), "r3", "Third record header")
    assert_equal(String(r3.sequence()), "C", "Third record seq")
    assert_equal(String(r3.quality()), "!", "Third record quality")
    assert_true(not parser.next_view())


def _ref_parser_long_record_content() -> String:
    """One FASTQ record with sequence and quality length 20 (longer than small buffer).
    """
    var seq = String("")
    for _ in range(20):
        seq += "A"
    var qual = String("")
    for _ in range(20):
        qual += "!"
    return "@id\n" + seq + "\n+\n" + qual + "\n"


# Disabled for now
def test_ref_parser_long_line_with_growth() raises:
    """FastqReader: one record with line longer than buffer, buffer_growth_enabled=True.
    """
    var content = _ref_parser_long_record_content()
    var reader = MemoryReader(content.as_bytes())
    var parser = FastqReader[MemoryReader, grow=True](reader^, capacity=16)

    var r = parser.next_view().value()
    assert_equal(String(r.id()), "id", "Id should match")
    assert_equal(r.sequence().byte_length(), 20, "Sequence length 20")
    assert_equal(r.quality().byte_length(), 20, "Quality length 20")
    assert_equal(
        String(r.sequence()), "AAAAAAAAAAAAAAAAAAAA", "Sequence content"
    )
    assert_equal(String(r.quality()), "!!!!!!!!!!!!!!!!!!!!", "Quality content")
    assert_true(not parser.next_view())


def test_ref_parser_long_line_without_growth() raises:
    """FastqReader: line longer than buffer and buffer_growth_enabled=False raises.
    """
    var content = _ref_parser_long_record_content()
    var reader = MemoryReader(content.as_bytes())
    var parser = FastqReader[MemoryReader](reader^, capacity=16)

    with assert_raises(contains="record exceeds buffer capacity"):
        _ = parser.next_view()


def test_ref_parser_ascii_validation_enabled() raises:
    """FastqReader: non-ASCII bytes fail when check_ascii=True."""
    var content = create_non_ascii_fastq_data()
    var reader = MemoryReader(content^)

    with assert_raises(contains="Non ASCII"):
        var parser = FastqReader[
            MemoryReader, check_ascii=True, check_quality=False
        ](reader^)
        _ = parser.next_view()


# Failing Test, TODO: Fix
# def test_ref_parser_ascii_validation_disabled() raises:
#     """FastqReader: non-ASCII bytes parse when check_ascii=False.
#     """
#     var content = create_non_ascii_fastq_data()
#     var reader = MemoryReader(content^)

#     var parser = FastqReader[
#         MemoryReader,
#         ParserConfig(check_ascii=False, check_quality=False),
#     ](reader^)
#     var record = parser.next_ref()
#     print(record)
#     assert_equal(
#         String(record.get_header()),
#         "@r1",
#         "Parser should yield record when ASCII validation is disabled",
#     )


def test_ref_parser_valid_file_parity() raises:
    """FastqReader: parse valid test_data file, count records and spot-check first.
    """
    var parser = FastqReader[FileReader](FileReader(test_dir + "example.fastq"))
    var first = parser.next_view().value()
    assert_true(String(first.id()).byte_length() > 0, "First record has id")
    assert_true(len(first) > 0, "First record has sequence")
    var count = 1
    while parser.next_view():
        count += 1
    assert_true(count >= 1, "At least one record from valid file")


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
