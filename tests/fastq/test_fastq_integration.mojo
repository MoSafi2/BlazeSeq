"""Integration tests: FASTQ read → parse → write (plain/gzip) → read → parse → compare.

Round-trips FASTQ through plain and gzipped paths and asserts re-parsed records
match the originals (full record equality: id, sequence, quality, phred_offset).

Small fixtures: tests/test_data/fastq_parser/example.fastq (3 records).
Large fixtures: generated synthetic reads written to tests/test_data/ (see
generate_synthetic_fastq_fixtures) so round-trip tests can run on larger data.
"""

from std.pathlib import Path
from std.os import remove
from std.os.path import exists
from std.testing import assert_equal, TestSuite
from blazeseq.fastq.record import FastqRecord
from blazeseq.fastq.reader import FastqReader
from blazeseq.io.readers import _FileReader, GZFile
from blazeseq import open_writer
from blazeseq.fastq.synthetic import generate_synthetic_fastq_buffer

comptime EXAMPLE_FASTQ = "tests/test_data/fastq_parser/example.fastq"
comptime SCHEMA = "sanger"

# Synthetic fixture size (number of reads) for large round-trip tests
comptime NUM_SYNTHETIC_READS = 1000
comptime SYNTHETIC_MIN_LEN = 50
comptime SYNTHETIC_MAX_LEN = 150
comptime SYNTHETIC_MIN_PHRED = 0
comptime SYNTHETIC_MAX_PHRED = 40

comptime SYNTHETIC_PLAIN_PATH = (
    "tests/test_data/fastq_integration_synthetic.fastq"
)
comptime SYNTHETIC_GZ_PATH = (
    "tests/test_data/fastq_integration_synthetic.fastq.gz"
)


# ---------------------------------------------------------------------------
# Helper: full record comparison
# ---------------------------------------------------------------------------


def assert_fastq_records_equal(
    a: FastqRecord, b: FastqRecord, msg: String = ""
) raises:
    """Assert two FastqRecords are equal on all fields (not just sequence)."""
    assert_equal(
        String(a.id()),
        String(b.id()),
        "id mismatch" + (" " + msg) if msg.byte_length() else "",
    )
    assert_equal(
        String(a.sequence()),
        String(b.sequence()),
        "sequence mismatch" + (" " + msg) if msg.byte_length() else "",
    )
    assert_equal(
        String(a.quality()),
        String(b.quality()),
        "quality mismatch" + (" " + msg) if msg.byte_length() else "",
    )
    assert_equal(
        a._phred_offset,
        b._phred_offset,
        "phred_offset mismatch" + (" " + msg) if msg.byte_length() else "",
    )


# ---------------------------------------------------------------------------
# Helper: parse all records from a plain file
# ---------------------------------------------------------------------------


def parse_plain_fastq(path: String) raises -> List[FastqRecord]:
    """Parse a plain FASTQ file into a list of FastqRecords."""
    var records = List[FastqRecord]()
    var parser = FastqReader[_FileReader](_FileReader(Path(path)), SCHEMA)
    for record in parser.records():
        records.append(record.copy())
    return records^


# ---------------------------------------------------------------------------
# Helper: generate synthetic FASTQ and write to plain + gzip (large fixtures)
# ---------------------------------------------------------------------------


def generate_synthetic_fastq_fixtures() raises:
    """Generate synthetic reads, write to plain and gzip files for large fixtures.
    Writes to SYNTHETIC_PLAIN_PATH and SYNTHETIC_GZ_PATH.
    """
    var buf = generate_synthetic_fastq_buffer(
        NUM_SYNTHETIC_READS,
        SYNTHETIC_MIN_LEN,
        SYNTHETIC_MAX_LEN,
        SYNTHETIC_MIN_PHRED,
        SYNTHETIC_MAX_PHRED,
        SCHEMA,
    )
    with open_writer(Path(SYNTHETIC_PLAIN_PATH)) as writer:
        writer.write_bytes(buf)
    with open_writer(SYNTHETIC_GZ_PATH) as writer:
        writer.write_bytes(buf)


# ---------------------------------------------------------------------------
# Helper: parse all records from a gzipped file
# ---------------------------------------------------------------------------


def parse_gzip_fastq(path: String) raises -> List[FastqRecord]:
    """Parse a gzipped FASTQ file into a list of FastqRecords."""
    var records = List[FastqRecord]()
    var parser = FastqReader[GZFile](GZFile(path, "rb"), SCHEMA)
    for record in parser.records():
        records.append(record.copy())
    return records^


# ---------------------------------------------------------------------------
# Plain round-trip: example.fastq → parse → write plain → read → parse → compare
# ---------------------------------------------------------------------------


def test_plain_roundtrip() raises:
    var original = parse_plain_fastq(EXAMPLE_FASTQ)
    var out_path = Path("tests/test_data/fastq_integration_plain.fastq")
    with open_writer(out_path) as writer:
        for record in original:
            writer.write(record)

    var reread = parse_plain_fastq(
        "tests/test_data/fastq_integration_plain.fastq"
    )
    assert_equal(len(original), len(reread), "Record count mismatch")
    for i in range(len(original)):
        assert_fastq_records_equal(
            original[i], reread[i], "record " + String(i)
        )
    print("✓ test_plain_roundtrip passed")


# ---------------------------------------------------------------------------
# Plain → gzip round-trip: example.fastq → parse → write gzip → read gzip → parse → compare
# ---------------------------------------------------------------------------


def test_plain_to_gzip_roundtrip() raises:
    var original = parse_plain_fastq(EXAMPLE_FASTQ)
    var gz_path = "tests/test_data/fastq_integration_plain2gz.fastq.gz"
    with open_writer(gz_path) as writer:
        for record in original:
            writer.write(record)

    var reread = parse_gzip_fastq(gz_path)
    assert_equal(len(original), len(reread), "Record count mismatch")
    for i in range(len(original)):
        assert_fastq_records_equal(
            original[i], reread[i], "record " + String(i)
        )
    print("✓ test_plain_to_gzip_roundtrip passed")


# ---------------------------------------------------------------------------
# Gzip round-trip: generate .fastq.gz from example.fastq → parse gzip → write plain → read → parse → compare
# ---------------------------------------------------------------------------


def test_gzip_roundtrip() raises:
    var original = parse_plain_fastq(EXAMPLE_FASTQ)
    var gz_path = "tests/test_data/fastq_integration_roundtrip.fastq.gz"
    with open_writer(gz_path) as writer:
        for record in original:
            writer.write(record)

    var from_gz = parse_gzip_fastq(gz_path)
    var plain_path = "tests/test_data/fastq_integration_from_gz_plain.fastq"
    with open_writer(Path(plain_path)) as writer:
        for record in from_gz:
            writer.write(record)

    var reread = parse_plain_fastq(plain_path)
    assert_equal(len(from_gz), len(reread), "Record count mismatch")
    for i in range(len(from_gz)):
        assert_fastq_records_equal(from_gz[i], reread[i], "record " + String(i))
    print("✓ test_gzip_roundtrip passed")


# ---------------------------------------------------------------------------
# Gzip → gzip round-trip: generated .fastq.gz → parse → write gzip → read gzip → parse → compare
# ---------------------------------------------------------------------------


def test_gzip_to_gzip_roundtrip() raises:
    var original = parse_plain_fastq(EXAMPLE_FASTQ)
    var gz_in_path = "tests/test_data/fastq_integration_input.fastq.gz"
    with open_writer(gz_in_path) as writer:
        for record in original:
            writer.write(record)

    var from_gz = parse_gzip_fastq(gz_in_path)
    var gz_out_path = "tests/test_data/fastq_integration_gz2gz.fastq.gz"
    with open_writer(gz_out_path) as writer:
        for record in from_gz:
            writer.write(record)

    var reread = parse_gzip_fastq(gz_out_path)
    assert_equal(len(from_gz), len(reread), "Record count mismatch")
    for i in range(len(from_gz)):
        assert_fastq_records_equal(from_gz[i], reread[i], "record " + String(i))
    print("✓ test_gzip_to_gzip_roundtrip passed")


# ---------------------------------------------------------------------------
# Synthetic (large) fixtures: generate then round-trip on synthetic plain/gzip
# ---------------------------------------------------------------------------


def test_synthetic_plain_roundtrip() raises:
    """Round-trip on large synthetic plain fixture."""
    if not exists(Path(SYNTHETIC_PLAIN_PATH)):
        generate_synthetic_fastq_fixtures()
    var original = parse_plain_fastq(SYNTHETIC_PLAIN_PATH)
    var out_path = Path(
        "tests/test_data/fastq_integration_synthetic_plain_out.fastq"
    )
    with open_writer(out_path) as writer:
        for record in original:
            writer.write(record)
    var reread = parse_plain_fastq(
        "tests/test_data/fastq_integration_synthetic_plain_out.fastq"
    )
    assert_equal(
        len(original), len(reread), "Record count mismatch (synthetic plain)"
    )
    for i in range(len(original)):
        assert_fastq_records_equal(
            original[i], reread[i], "synthetic plain record " + String(i)
        )
    print(
        "✓ test_synthetic_plain_roundtrip passed ("
        + String(len(original))
        + " records)"
    )


def test_synthetic_plain_to_gzip_roundtrip() raises:
    """Round-trip: large synthetic plain → write gzip → read gzip → compare."""
    if not exists(Path(SYNTHETIC_PLAIN_PATH)):
        generate_synthetic_fastq_fixtures()
    var original = parse_plain_fastq(SYNTHETIC_PLAIN_PATH)
    var gz_path = (
        "tests/test_data/fastq_integration_synthetic_plain2gz_out.fastq.gz"
    )
    with open_writer(gz_path) as writer:
        for record in original:
            writer.write(record)
    var reread = parse_gzip_fastq(gz_path)
    assert_equal(
        len(original),
        len(reread),
        "Record count mismatch (synthetic plain→gzip)",
    )
    for i in range(len(original)):
        assert_fastq_records_equal(
            original[i], reread[i], "synthetic plain→gzip record " + String(i)
        )
    print(
        "✓ test_synthetic_plain_to_gzip_roundtrip passed ("
        + String(len(original))
        + " records)"
    )


def test_synthetic_gzip_roundtrip() raises:
    """Round-trip: large synthetic gzip → write plain → read plain → compare."""
    var original = parse_gzip_fastq(SYNTHETIC_GZ_PATH)
    var plain_path = (
        "tests/test_data/fastq_integration_synthetic_gz2plain_out.fastq"
    )
    with open_writer(Path(plain_path)) as writer:
        for record in original:
            writer.write(record)
    var reread = parse_plain_fastq(plain_path)
    assert_equal(
        len(original), len(reread), "Record count mismatch (synthetic gzip)"
    )
    for i in range(len(original)):
        assert_fastq_records_equal(
            original[i], reread[i], "synthetic gzip record " + String(i)
        )
    print(
        "✓ test_synthetic_gzip_roundtrip passed ("
        + String(len(original))
        + " records)"
    )


def test_synthetic_gzip_to_gzip_roundtrip() raises:
    """Round-trip: large synthetic gzip → write gzip → read gzip → compare."""
    var original = parse_gzip_fastq(SYNTHETIC_GZ_PATH)
    var gz_out_path = (
        "tests/test_data/fastq_integration_synthetic_gz2gz_out.fastq.gz"
    )
    with open_writer(gz_out_path) as writer:
        for record in original:
            writer.write(record)
    var reread = parse_gzip_fastq(gz_out_path)
    assert_equal(
        len(original),
        len(reread),
        "Record count mismatch (synthetic gzip→gzip)",
    )
    for i in range(len(original)):
        assert_fastq_records_equal(
            original[i], reread[i], "synthetic gzip→gzip record " + String(i)
        )
    print(
        "✓ test_synthetic_gzip_to_gzip_roundtrip passed ("
        + String(len(original))
        + " records)"
    )


# ---------------------------------------------------------------------------
# Cleanup: remove files produced by tests
# ---------------------------------------------------------------------------


def cleanup_fastq_integration_files() raises:
    """Remove all files written by integration tests (ignore missing files)."""
    var paths = List[String]()
    paths.append(SYNTHETIC_PLAIN_PATH)
    paths.append(SYNTHETIC_GZ_PATH)
    paths.append("tests/test_data/fastq_integration_plain.fastq")
    paths.append("tests/test_data/fastq_integration_plain2gz.fastq.gz")
    paths.append("tests/test_data/fastq_integration_roundtrip.fastq.gz")
    paths.append("tests/test_data/fastq_integration_from_gz_plain.fastq")
    paths.append("tests/test_data/fastq_integration_input.fastq.gz")
    paths.append("tests/test_data/fastq_integration_gz2gz.fastq.gz")
    paths.append("tests/test_data/fastq_integration_synthetic_plain_out.fastq")
    paths.append(
        "tests/test_data/fastq_integration_synthetic_plain2gz_out.fastq.gz"
    )
    paths.append(
        "tests/test_data/fastq_integration_synthetic_gz2plain_out.fastq"
    )
    paths.append(
        "tests/test_data/fastq_integration_synthetic_gz2gz_out.fastq.gz"
    )
    for s in paths:
        try:
            remove(Path(s))
        except:
            pass  # file may not exist if test failed or was skipped


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main() raises:
    generate_synthetic_fastq_fixtures()  # create fixtures for synthetic round-trip tests
    TestSuite.discover_tests[__functions_in_module()]().run()
    cleanup_fastq_integration_files()
