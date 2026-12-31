"""Public byte streams and file ownership across format readers."""

from std.testing import TestSuite, assert_equal, assert_true, assert_raises
from blazeseq import (
    BamReader,
    BedReader,
    BgzfDecoder,
    BufferedReader,
    BytesIO,
    DelimitedReader,
    FaiReader,
    FastaReader,
    FastqReader,
    Gff3Reader,
    GtfReader,
    GzipDecoder,
    LineIterator,
    PairedFastqReader,
    SamReader,
    open_writer,
)


comptime FASTQ = "tests/test_data/fastq_parser/example.fastq"
comptime ALIGN = "tests/test_data/alignment/reads."


def test_bytes_io() raises:
    var stream = BytesIO()
    assert_true(stream.exhausted())
    stream.write_bytes("ABCDE".as_bytes())
    stream.seek(1)
    stream.write_bytes(List("XY".as_bytes()))
    var snapshot = stream.getvalue()
    assert_equal(snapshot, List("AXYDE".as_bytes()))
    assert_equal(stream.tell(), 3)
    assert_equal(stream.read_bytes(0), List[Byte]())
    assert_equal(stream.read_bytes(10), List("DE".as_bytes()))
    assert_true(stream.exhausted())
    stream.seek(4)
    stream.write_bytes("123".as_bytes())
    with assert_raises():
        stream.seek(8)
    assert_equal(stream.tell(), 7)
    stream.reset()
    assert_equal(stream.read_bytes(), List("AXYD123".as_bytes()))
    assert_equal(stream^.into_bytes(), List("AXYD123".as_bytes()))
    assert_equal(snapshot, List("AXYDE".as_bytes()))


def test_buffered_memory_output() raises:
    var stream = BytesIO("head....")
    stream.seek(4)
    with open_writer(stream, capacity=2) as writer:
        writer.write("data")
    assert_equal(stream.tell(), 8)
    assert_equal(stream.getvalue(), List("headdata".as_bytes()))
    var compressed = BytesIO()
    with open_writer(compressed, compression=.gzip) as writer:
        writer.write("@a\nAC\n+\n!!\n")
    compressed.reset()
    var reader = FastqReader(GzipDecoder(compressed^))
    assert_true(Bool(reader.next_view()))
    assert_true(not reader.next_view())


def test_fastq_files() raises:
    for suffix in ["", ".gz", ".bgz"]:
        var file = open(FASTQ + suffix, "r")
        var reader = FastqReader(file^, threads=2)
        var count = 0
        for _ in reader.records():
            count += 1
        assert_equal(count, 3)
    var advanced = open(FASTQ, "r")
    _ = advanced.seek(78)  # start of the second record
    var rest = FastqReader(advanced^)
    var remaining = 0
    for _ in rest.records():
        remaining += 1
    assert_equal(remaining, 2)
    var mates = PairedFastqReader(open(FASTQ, "r"), open(FASTQ + ".gz", "r"))
    assert_true(Bool(mates.next_view()))


def test_alignment_files() raises:
    var bam = BamReader(open(ALIGN + "bam", "r"), workers=2)
    var first = bam.tell()
    assert_true(Bool(bam.next_view()))
    bam.seek(first)
    assert_true(bam.tell() == first)
    var sam = SamReader(open(ALIGN + "sam.gz", "r"))
    assert_true(Bool(sam.next_view()))
    var indexed = SamReader.open_bgzf(open(ALIGN + "sam.bgz", "r"))
    assert_true(Bool(indexed.next_view()))


def test_text_files() raises:
    var empty = "tests/test_data/fastq_parser/empty.fastq"
    var fasta = FastaReader(
        open("tests/test_data/fastq_parser/example.fasta", "r")
    )
    assert_true(Bool(fasta.next_header()))
    var bed = BedReader[3](open("tests/test_data/bed_parser/bed3.bed", "r"))
    assert_true(Bool(bed.next_view()))
    var fai = FaiReader(open(empty, "r"))
    var gff = Gff3Reader(open(empty, "r"))
    var gtf = GtfReader(open(empty, "r"))
    var rows = DelimitedReader(open(empty, "r"))
    assert_true(not fai.next_view() and not gff.next_view())
    assert_true(not gtf.next_view() and not rows.next_view())


def test_byte_streams() raises:
    var buf = BufferedReader(open(FASTQ, "r"))
    assert_true(len(buf) > 0)
    var lines = LineIterator(open(FASTQ, "r"))
    assert_true(len(lines.buffer) > 0)
    var decoded = BgzfDecoder(open(FASTQ + ".bgz", "r"))
    var data = BufferedReader(decoded^)
    assert_true(len(data) > 0)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
