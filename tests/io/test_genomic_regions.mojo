"""Independent native and normalized coordinate expectations for each reader."""

from std.testing import TestSuite, assert_equal, assert_raises, assert_true
from blazeseq import (
    BedReader,
    Gff3Reader,
    GtfReader,
    SamReader,
    BamReader,
    MemoryReader,
    Interval,
    Position,
    Region,
    Strand,
    Alignment,
)
from blazeseq.byte_string import BString
from blazeseq.gff.record import parse_target_attribute


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()


def test_boundaries() raises:
    var one = Interval(Position(11), Position(11))
    assert_equal(one.start(), 10)
    assert_equal(one.end(), 11)
    assert_equal(one.length(), 1)
    assert_true(one.contains(Position(11)))
    assert_true(not one.contains(Position(10)))
    assert_true(not one.contains(Position(12)))
    assert_true(not one.intersects(Interval(11, 12)))
    var empty = Interval(10, 10)
    assert_true(not empty.intersects(Interval(9, 12)))
    assert_true(not Interval(9, 12).intersects(empty))
    with assert_raises():
        _ = Position(0)
    with assert_raises():
        _ = Interval(11, 10)
    with assert_raises():
        _ = Interval(Position(11), Position(10))
    with assert_raises():
        _ = Region("r", -1, 0)


def _check(row: Region) raises:
    assert_true(row.intersects(Region("chr1", 10, 11)))
    assert_true(not row.intersects(Region("chr2", 10, 11)))
    assert_true(not row.intersects(Region("chr1", 9, 10)))
    assert_true(not row.intersects(Region("chr1", 11, 12)))


def test_bed() raises:
    var reader = BedReader[8, MemoryReader](
        MemoryReader("chr1\t10\t11\ta\t0\t.\t10\t10\n")
    )
    var view = reader.next_view().value().copy()
    assert_equal(view.chrom_start(), 10)
    assert_equal(view.chrom_end(), 11)
    assert_equal(view.interval().start_position().value().get(), 11)
    assert_equal(view.interval().end_position().value().get(), 11)
    assert_true(view.strand().value() == Strand.Unstranded)
    assert_true(view.thick_interval().value().is_empty())
    assert_true(view.intersects(Region("chr1", 10, 11)))
    _check(view.to_region())
    var record = view.to_record()
    _check(record.region)
    assert_equal(record.interval().start(), 10)
    assert_true(record.thick_interval().value().is_empty())
    assert_true("chr1\t10\t11\t" in String(record))
    var reread = BedReader[8, MemoryReader](MemoryReader(String(record)))
    _check(reread.next_view().value().to_region())


def test_empty_bed() raises:
    var reader = BedReader[3, MemoryReader](
        MemoryReader(
            "r\t0\t0\nr\t10\t10\nr\t18446744073709551615\t18446744073709551615\n"
        )
    )
    for offset in [UInt64(0), UInt64(10), UInt64.max]:
        var view = reader.next_view().value().copy()
        assert_equal(view.interval().start(), offset)
        assert_true(view.interval().is_empty())
        assert_true(
            not view.interval().start_position()
            and not view.interval().end_position()
        )
        var saved = view.to_record()
        assert_true(saved.interval().is_empty())
        assert_true(
            not saved.interval().start_position()
            and not saved.interval().end_position()
        )
        assert_true(not saved.thick_interval())


def test_gff3() raises:
    var reader = Gff3Reader(
        MemoryReader(
            "##gff-version 3\n##sequence-region chr%31 11 11\n"
            "chr%31\ts\tgene\t11\t11\t.\t?\t.\tID=g\n"
        )
    )
    var view = reader.next_view().value().copy()
    assert_equal(view.start(), 11)
    assert_equal(view.end(), 11)
    assert_equal(view.interval().start_position().value().get(), 11)
    assert_equal(view.interval().end_position().value().get(), 11)
    assert_true(view.strand().value() == Strand.Unknown)
    assert_true(view.intersects(Region("chr1", 10, 11)))
    _check(view.to_region())
    var record = view.to_record()
    _check(record.region)
    assert_equal(record.region.bounds.start(), 10)
    assert_equal(record.interval().end_position().value().get(), 11)
    assert_true("chr1\ts\tgene\t11\t11\t.\t?\t" in String(record))
    var reread = Gff3Reader(MemoryReader(String(record)))
    _check(reread.next_view().value().to_region())
    _check(reader.sequence_regions()[0])
    var target = parse_target_attribute(BString("chr1 11 11 +"))
    _check(target.region)
    with assert_raises():
        _ = parse_target_attribute(BString("chr1 0 11"))


def test_gtf() raises:
    var reader = GtfReader(
        MemoryReader(
            'chr1\ts\texon\t11\t11\t.\t.\t.\tgene_id "g"; transcript_id "t";\n'
        )
    )
    var view = reader.next_view().value().copy()
    assert_equal(view.start(), 11)
    assert_equal(view.end(), 11)
    assert_equal(view.interval().start(), 10)
    assert_equal(view.interval().end(), 11)
    assert_true(view.strand().value() == Strand.Unstranded)
    assert_true(view.intersects(Region("chr1", 10, 11)))
    _check(view.to_region())
    var record = view.to_record()
    _check(record.region)
    assert_equal(record.interval().start_position().value().get(), 11)
    assert_equal(record.interval().end_position().value().get(), 11)
    assert_true("chr1\ts\texon\t11\t11\t.\t.\t" in String(record))
    var reread = GtfReader(MemoryReader(String(record)))
    _check(reread.next_view().value().to_region())
    var bad = GtfReader(MemoryReader("r\ts\tgene\t1\t1\t.\t?\t.\t.\n"))
    with assert_raises():
        _ = bad.next_view().value().strand()


def _pair[T: Alignment](row: T) raises:
    assert_equal(row.start().value(), 0)
    assert_equal(row.start_position().value().get(), 1)
    assert_equal(row.mate_start().value(), 10)
    assert_equal(row.mate_start_position().value().get(), 11)
    assert_equal(row.interval().value().end_position().value().get(), 3)
    assert_equal(row.interval().value().start(), 0)
    assert_equal(row.interval().value().end(), 3)
    assert_true(row.to_region().value().intersects(Region("chr1", 2, 3)))
    assert_true(not row.intersects(Region("chr1", 3, 4)))


def test_sam_bam() raises:
    var sam = SamReader("tests/test_data/alignment/reads.sam.gz")
    var bam = BamReader("tests/test_data/alignment/reads.bam")
    var a = sam.next_view().value()
    var b = bam.next_view().value()
    _pair(a)
    _pair(b)
    _pair(a.to_record())
    _pair(b.to_record())
    var unplaced = bam.next_view().value()
    assert_true(not unplaced.start_position() and not unplaced.to_region())
    assert_true(not unplaced.overlap_interval())
    var placed = bam.next_view().value()
    assert_equal(placed.start_position().value().get(), 100)
    assert_true(not placed.interval() and not placed.to_region())
    assert_true(placed.intersects(Region("chr1", 99, 100)))
    var reader = SamReader(
        MemoryReader("a\t0\tchr1\t11\t60\t2I\t*\t0\t0\tAC\t!!\n")
    )
    var zero = reader.next_view().value()
    assert_true(zero.interval().value().is_empty())
    assert_true(not zero.interval().value().end_position())
    assert_equal(zero.overlap_interval().value().length(), 1)
    assert_true(zero.intersects(Region("chr1", 10, 11)))


def test_annotation_to_bam_query() raises:
    from blazeseq import Index

    var gff = Gff3Reader(MemoryReader("chr1\ts\tgene\t3\t3\t.\t+\t.\tID=g\n"))
    var bed = BedReader[3, MemoryReader](MemoryReader("chr1\t2\t3\n"))
    var gtf = GtfReader(
        MemoryReader(
            'chr1\ts\texon\t3\t3\t.\t+\t.\tgene_id "g"; transcript_id "t";\n'
        )
    )
    var regions = List[Region]()
    regions.append(gff.next_view().value().to_region())
    regions.append(bed.next_view().value().to_region())
    regions.append(gtf.next_view().value().to_region())
    var bam = BamReader("tests/test_data/alignment/indexed.bam")
    var index = Index("tests/test_data/alignment/indexed.bam.bai")
    for region in regions:
        var hits = bam.query(index, region)
        assert_equal(String(hits.next_view().value().qname()), "one")
        assert_true(not hits.next_view())
    with assert_raises(contains="outside"):
        _ = index.plan(bam.header(), Region("chr1", Interval(0, UInt64.max)))


def test_last_representable_bases() raises:
    var gtf = GtfReader(
        MemoryReader(
            "r\ts\texon\t18446744073709551614\t18446744073709551615\t.\t+\t.\tgene_id"
            ' "g"; transcript_id "t";\n'
        )
    )
    var record = gtf.next_record().value().copy()
    assert_equal(record.interval().length(), 2)
    assert_equal(
        record.interval().start_position().value().get(), UInt64.max - 1
    )
    assert_equal(record.interval().end_position().value().get(), UInt64.max)
    var bed = BedReader[3, MemoryReader](
        MemoryReader("r\t18446744073709551613\t18446744073709551615\n")
    )
    var view = bed.next_view().value().copy()
    assert_true(view.interval() == record.interval())
    assert_true(view.intersects(record.region))
    assert_equal(view.interval().start_position().value().get(), UInt64.max - 1)
    assert_equal(view.interval().end_position().value().get(), UInt64.max)


def test_bed_writer_preserves_blocks_and_extras() raises:
    var line = "chr1\t10\t20\tx\t3\t-\t11\t19\t1,2,3\t2\t3,4\t0,6\ta\tb\n"
    var reader = BedReader[12, MemoryReader](MemoryReader(line))
    assert_equal(String(reader.next_record().value()), line)
