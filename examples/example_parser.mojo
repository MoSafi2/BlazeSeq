"""Example: Using `FastqReader` for FASTQ parsing.

This example demonstrates:
1. `FastqReader`: Parsing records one at a time with validation (ASCII + quality schema)
2. `FastqReader`: Parsing with validation disabled for maximum speed

Use `parser.records()` for owned `FastqRecord`s, `parser.views()` for zero-copy `FastqView`s,
or `parser.batches()` for `FastqBatch` (SoA). Direct methods: `next_record()`, `next_view()`, `next_batch()`.

Usage:
    pixi run mojo run examples/example_parser.mojo /path/to/file.fastq
"""

from blazeseq import FastqReader, FileReader
from std.pathlib import Path
from std.sys import argv


# ---------------------------------------------------------------------------
# Example 1: FastqReader - Single record iteration via records()
# ---------------------------------------------------------------------------


def example_record_parser(file_path: String) raises:
    """
    Example using FastqReader to parse records one at a time via parser.records().
    Useful for streaming processing or when you need to process records individually.
    """
    print("=" * 60)
    print("Example 1: FastqReader - Single record iteration")
    print("=" * 60)
    print()

    var parser = FastqReader[check_ascii=True, check_quality=True](file_path)

    var record_count = 0
    var total_base_pairs = 0

    for record in parser.records():
        record_count += 1
        total_base_pairs += len(record)

        # Print first 3 records as examples
        if record_count <= 3:
            print(t"Record {record_count}:")
            print(t"  Id: {record.id()}")
            print(t"  Sequence length: {len(record)}")
            print(t"  Quality length: {record.quality().byte_length()}")
            print()

    print("Summary:")
    print(t"  Total records: {record_count}")
    print(t"  Total base pairs: {total_base_pairs}")
    print()


# ---------------------------------------------------------------------------
# Example 2: FastqReader - No validation (faster)
# ---------------------------------------------------------------------------


def example_record_parser_no_validation(file_path: String) raises:
    """
    Example using FastqReader with validation disabled for maximum speed.
    Use when you trust the input data format.
    """
    print("=" * 60)
    print("Example 2: FastqReader - No validation (faster)")
    print("=" * 60)
    print()

    # Disable both ASCII and quality validation for maximum performance
    var parser = FastqReader[check_ascii=False, check_quality=False](file_path)

    var record_count = 0
    var total_base_pairs = 0

    for record in parser.records():
        record_count += 1
        total_base_pairs += len(record)

        # Print first 3 records as examples
        if record_count <= 3:
            print(t"Record {record_count}:")
            print(t"  Id: {record.id()}")
            print(t"  Sequence length: {len(record)}")
            print(t"  Quality length: {record.quality().byte_length()}")
            print()

    print("Summary:")
    print(t"  Total records: {record_count}")
    print(t"  Total base pairs: {total_base_pairs}")
    print()


# ---------------------------------------------------------------------------
# Example 3: FastqReader - Parsing in batches
# ---------------------------------------------------------------------------


def example_batched_parser(file_path: String) raises:
    """
    Example using FastqReader for parsing in batches.
    Use parser.batches() for FastqBatch (SoA) when you need batch processing.
    """
    print("=" * 60)
    print("Example 3: FastqReader - Parsing in batches")
    print("=" * 60)
    print()

    var parser = FastqReader[check_ascii=True, check_quality=True](file_path)

    var record_count = 0
    var total_base_pairs = 0
    var batch_no = 0

    for batch in parser.batches():
        if batch_no == 0:
            for i in range(3):
                var rec = batch.get_ref(i)
                print(t"Record {i + 1}:")
                print(t"  Id: {rec.id()}")
                print(t"  Sequence length: {len(rec)}")
                print(t"  Quality length: {rec.quality().byte_length()}")
                print()
            batch_no += 1
        record_count += batch.num_records()
        total_base_pairs += batch.seq_len()

    print("Summary:")
    print(t"  Total records: {record_count}")
    print(t"  Total base pairs: {total_base_pairs}")
    print()


# ---------------------------------------------------------------------------
# Main entry point
# ---------------------------------------------------------------------------


def main() raises:
    """Main function that runs FastqReader examples."""

    var args = argv()
    if len(args) < 2:
        print(
            "Usage: mojo run examples/example_parser.mojo /path/to/file.fastq"
        )
        return

    var file_path = args[1]

    example_record_parser(file_path)
    example_record_parser_no_validation(file_path)
    example_batched_parser(file_path)

    print("=" * 60)
    print("All examples completed!")
    print("=" * 60)
