"""Subprocess assertions for scripts/check_readers.py."""
from std.sys import argv
from std.testing import assert_equal, assert_raises, assert_true
from blazeseq import (
    BedReader,
    FaiReader,
    FastaReader,
    MemoryReader,
    Gff3Reader,
    GtfReader,
    DelimitedReader,
    GZFile,
)


def main() raises:
    var root = String(argv()[1])
    for suffix in ["", ".data"]:
        var b = BedReader[6](root + "bed" + suffix)
        var f = FastaReader(root + "fa" + suffix)
        var i = FaiReader(root + "fai" + suffix)
        var g = Gff3Reader(root + "gff" + suffix)
        var t = GtfReader(root + "gtf" + suffix)
        var d = DelimitedReader(root + "tsv" + suffix, has_header=True)
        assert_equal(b.next_record().value().chrom_end(), UInt64(3))
        assert_equal(len(f.next_record().value()), 3)
        assert_equal(i.next_record().value().length(), Int64(3))
        assert_equal(g.next_record().value().end(), UInt64(3))
        assert_equal(t.next_record().value().end(), UInt64(3))
        assert_equal(len(d.next_record().value()), 2)
        assert_true(
            not b.next_view() and not f.next_view() and not i.next_view()
        )
        assert_true(
            not g.next_view() and not t.next_view() and not d.next_view()
        )

    for name in ["crc", "short"]:
        with assert_raises():
            var f = FastaReader(root + name, capacity=4096)
            while f.next_header():
                f.skip_sequence()
        with assert_raises():
            var legacy = FastaReader(GZFile(root + name, "rb"))
            while legacy.next_header():
                legacy.skip_sequence()

    var count = 0
    var bed = BedReader[3, MemoryReader](MemoryReader("x\t1\t2\nx\t2\tbad\n"))
    for _ in bed.records():
        count += 1
    var gff = Gff3Reader(MemoryReader("bad\n"))
    for _ in gff.views():
        count += 1
    var gtf = GtfReader(MemoryReader("bad\n"))
    for _ in gtf.records():
        count += 1
    var fasta = FastaReader(MemoryReader(">a\nC\n>b\n"))
    for _ in fasta.views():
        count += 1
    var fai = FaiReader(MemoryReader("bad\n"))
    for _ in fai.views():
        count += 1
    var rows = DelimitedReader(MemoryReader("a\tb\nc"))
    for _ in rows.records():
        count += 1
    assert_equal(count, 3)
