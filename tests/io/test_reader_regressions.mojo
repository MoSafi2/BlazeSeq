"""Boundary and round-trip regressions for the checked reader APIs."""

from std.testing import TestSuite, assert_equal, assert_raises, assert_true
from blazeseq import (
    BedReader,
    FastaReader,
    Gff3Reader,
    Gff3Record,
    GtfReader,
    GtfRecord,
    BytesIO,
)
from blazeseq.byte_string import BString
from blazeseq.gff.record import parse_target_attribute


def test_indented_fasta_headers_across_refills() raises:
    for size in range(1, 13):
        var reader = FastaReader(
            BytesIO("  >a\nAC\n  >b\r\nGT\n\t>c\n G>T"),
            capacity=size,
            max_capacity=12,
        )
        assert_equal(String(reader.next_record().value().sequence()), "AC")
        assert_equal(String(reader.next_header().value()), "b")
        reader.skip_sequence()
        var last = reader.next_view().value().copy()
        assert_equal(String(last.id()), "c")
        assert_equal(String(last.sequence()), " G>T")
        assert_true(not reader.next_record())


def test_fasta_limit_reports_offending_chunk() raises:
    var r = FastaReader(
        BytesIO(">x\nAA\nAA\n"), capacity=3, max_capacity=3
    )
    try:
        _ = r.next_view()
    except e:
        assert_equal(e.line_number, 3)
        assert_equal(e.file_position, Int64(6))
        assert_true(not r.has_more())
        return
    raise Error("Expected sequence capacity error")


def test_bed_empty_endpoints_and_adjacency() raises:
    var reader = BedReader[3, BytesIO](
        BytesIO("x\t0\t0\nx\t5\t5\nx\t0\t1\nx\t1\t2")
    )
    for _ in range(2):
        var v = reader.next_view().value().copy()
        var rec = v.to_record()
        assert_true(v.interval().is_empty() and rec.interval().is_empty())
        assert_true(
            not v.interval().end_position()
            and not rec.interval().end_position()
        )
    var left = reader.next_view().value().interval()
    var right = reader.next_record().value().interval()
    assert_equal(left.length(), UInt64(1))
    assert_true(not left.intersects(right))


def test_bed_thick_bounds() raises:
    var prefix = String("chr1\t10\t20\tx\t1\t+\t")
    for bounds in ["0\t15", "12\t30", "17\t16", "3\t3"]:
        var r = BedReader[8, BytesIO](BytesIO(prefix + bounds))
        var v = r.next_view().value().copy()
        with assert_raises(contains="thick"):
            _ = v.thick_interval()
        with assert_raises(contains="thick"):
            v.validate()
    var valid = BedReader[8, BytesIO](
        BytesIO(prefix + "10\t10\n" + prefix + "10\t20")
    )
    assert_true(valid.next_view().value().thick_interval().value().is_empty())
    assert_equal(
        valid.next_view().value().thick_interval().value().length(), UInt64(10)
    )


def test_empty_annotation_storage_has_no_coordinates() raises:
    var g = Gff3Record()
    var t = GtfRecord()
    assert_true(g.interval().is_empty() and t.interval().is_empty())
    assert_true(not g.interval().start_position())
    assert_true(not t.interval().end_position())
    var feature = String("x\t.\tgene\t1\t1\t.\t-\t.\t.")
    var gr = Gff3Reader(BytesIO(feature))
    var tr = GtfReader(BytesIO(feature))
    assert_true(gr.read_into(g) and tr.read_into(t))
    assert_equal(g.interval().length(), UInt64(1))
    assert_true(g.interval() == t.interval())


def test_gff3_seqid_roundtrip_preserves_following_features() raises:
    var tail = String("\t.\tgene\t1\t2\t.\t+\t.\t.\n")
    for key in ["%3Echr", "%23chr", "chr%201", "chr%2Fpatch"]:
        var r = Gff3Reader(
            BytesIO("##sequence-region " + key + " 1 2\n" + key + tail)
        )
        var v = r.next_view().value().copy()
        assert_equal(String(v.raw_seqid()), key)
        var owned = v.to_record()
        assert_equal(v.seqid(), owned.seqid())
        assert_true(v.intersects(owned.region))
        assert_equal(owned.seqid(), r.sequence_regions()[0].name.to_string())
        var again = Gff3Reader(BytesIO(String(owned) + "other" + tail))
        assert_equal(again.next_record().value().seqid(), owned.seqid())
        assert_equal(again.next_record().value().seqid(), "other")
        assert_true(not again.next_record())


def test_gff3_seqid_decoding_is_lazy() raises:
    var r = Gff3Reader(BytesIO("chr%ZZ\t.\tgene\t1\t2\t.\t+\t.\t."))
    var v = r.next_view().value().copy()
    assert_equal(String(v.raw_seqid()), "chr%ZZ")
    with assert_raises(contains="percent"):
        _ = v.seqid()


def test_gff3_duplicate_region_decoded_key() raises:
    var data = String(
        "##gff-version 3\n##sequence-region chr%201 1 10\n##sequence-region"
        " chr%20%31 2 3\n"
    )
    var strict = Gff3Reader[BytesIO, strict=True](BytesIO(data))
    with assert_raises(contains="Duplicate"):
        _ = strict.next_record()
    var permissive = Gff3Reader(BytesIO(data))
    assert_true(not permissive.next_record())
    assert_equal(len(permissive.sequence_regions()), 2)


def test_gff3_target_roundtrip() raises:
    var prefix = String("x\t.\tmatch\t1\t4\t.\t+\t.\tTarget=")
    for suffix in [" 1 4 +", " 1 4 -", " 1 4"]:
        var line = prefix + "foo%20bar%2Cb" + suffix + "\n"
        var r = Gff3Reader(BytesIO(line))
        var rec = r.next_record().value().copy()
        assert_equal(String(rec), line)
        var target = parse_target_attribute(rec.get_attribute("Target").value())
        assert_equal(target.region.name.to_string(), "foo bar,b")
        assert_equal(target.region.bounds.start(), UInt64(0))
        assert_equal(target.region.bounds.end(), UInt64(4))
    for bad in [
        "id 0 2",
        "id 1 0",
        "id 2 1",
        "id 1 2 +junk",
        "id 1 2 - extra",
        "id 1 2 ?",
    ]:
        with assert_raises():
            _ = parse_target_attribute(BString(bad))


def test_gtf_terminates_only_nonempty_attribute_lists() raises:
    var prefix = String("chr1\t.\tgene\t1\t3\t.\t+\t.\t")
    for attrs in [".", 'gene_id "x";', 'tag "x"; tag "y";']:
        var line = prefix + attrs + "\n"
        var r = GtfReader(BytesIO(line))
        assert_equal(String(r.next_record().value()), line)


def test_coding_feature_phase() raises:
    var g = Gff3Reader(BytesIO("x\t.\tSO:0000316\t1\t3\t.\t-\t.\t."))
    with assert_raises(contains="phase"):
        _ = g.next_record()
    for kind in ["start_codon", "stop_codon", "CDS"]:
        var prefix = "x\t.\t" + kind + "\t1\t3\t.\t-\t"
        var attrs = String('\tgene_id "g"; transcript_id "t";')
        var t = GtfReader[BytesIO, strict=True](
            BytesIO(prefix + "." + attrs)
        )
        with assert_raises(contains="frame"):
            _ = t.next_record()
        var legacy = GtfReader(
            BytesIO(prefix + "." + attrs), strict_mandatory_attrs=True
        )
        assert_true(legacy.next_record())
        var line = prefix + "0" + attrs + "\n"
        var valid = GtfReader[BytesIO, strict=True](BytesIO(line))
        assert_equal(String(valid.next_record().value()), line)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
