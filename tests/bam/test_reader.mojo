from blazeseq import SamReader, BamReader, AlignmentRecord, MemoryReader
from std.testing import TestSuite, assert_equal, assert_true, assert_raises

comptime ROOT = "tests/test_data/alignment/"


def test_parity() raises:
    for size in [1, 3, 4, 11, 23, 32, 100, 4096]:
        var bam = BamReader(ROOT + "reads.bam", capacity=size)
        var sam = SamReader(ROOT + "reads.sam.gz", capacity=size)
        assert_equal(bam.header().lengths[1], 2000)
        var count = 0
        while case .some(b) = bam.next_view():
            var s = sam.next_view().value()
            assert_equal(String(b.qname()), String(s.qname()))
            assert_equal(b.flags().bits, s.flags().bits)
            assert_equal(String(b.reference_name()), String(s.reference_name()))
            assert_equal(b.position().or_else(-1), s.position().or_else(-1))
            assert_equal(
                String(b.mate_reference_name()), String(s.mate_reference_name())
            )
            assert_equal(
                b.mate_position().or_else(-1), s.mate_position().or_else(-1)
            )
            assert_equal(
                b.mapping_quality().or_else(255),
                s.mapping_quality().or_else(255),
            )
            assert_equal(b.template_length(), s.template_length())
            assert_equal(String(b.cigar()), String(s.cigar()))
            assert_equal(String(b.sequence()), String(s.sequence()))
            assert_equal(String(b.quality()), String(s.quality()))
            assert_equal(b.sequence_length(), s.sequence_length())
            for i in range(b.sequence_length()):
                assert_equal(b.sequence()[i], s.sequence()[i])
            for i in range(len(b.quality())):
                assert_equal(b.phred(i), s.phred(i))
            count += 1
        assert_equal(count, 3)
        assert_true(not sam.next_view())


def retained() raises -> AlignmentRecord:
    var r = BamReader(ROOT + "reads.bam")
    var record = r.next_record()
    return record.take()


def test_owner() raises:
    var record = retained()
    var row = record.view()
    assert_equal(String(row.sequence()), "ACGTN")
    assert_equal(String(row.quality()), "!+5?I")
    assert_equal(String(row.cigar()), "1S2M1I1M")
    assert_equal(String(row.reference_name()), "chr1")
    assert_equal(String(row.mate_reference_name()), "chr2")
    assert_true(row.is_bam())
    assert_true(len(row.raw_tags()) > 0)
    var r = SamReader(ROOT + "reads.sam")
    assert_true(r.read_into(record))
    assert_true(not record.view().is_bam())
    assert_equal(String(record.view().sequence()), "ACGTN")


def test_iteration() raises:
    var f = open(ROOT + "reads.bam", "r")
    var r = BamReader(MemoryReader(f.read_bytes()))
    var count = 0
    for row in r.views():
        assert_equal(String(row.qname()), "pair1")
        break
    for rec in r.records():
        count += 1
        assert_true(rec.view().flags().is_unmapped())
    assert_equal(count, 2)


def test_errors() raises:
    with assert_raises(contains="Conflicting"):
        _ = BamReader(ROOT + "conflict.bam")
    var r = BamReader(ROOT + "truncated.bam")
    var record = AlignmentRecord()
    assert_true(r.read_into(record))
    assert_true(r.read_into(record))
    try:
        _ = r.read_into(record)
    except err:
        assert_equal(err.record_number, 3)
        assert_equal(String(record.view().qname()), "missing")
        return
    raise Error("Missing truncation error")


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()


def test_long_cigar() raises:
    var r = BamReader(ROOT + "long.bam", capacity=32)
    var row = r.next_view().value()
    assert_equal(row.sequence_length(), 65536)
    assert_equal(String(row.cigar()).byte_length(), 131072)
    assert_true(not r.next_view())
    var limited = BamReader(ROOT + "long.bam", capacity=32, max_capacity=65536)
    try:
        _ = limited.next_view()
    except e:
        assert_equal(e.record_number, 1)
        return
    raise Error("Record size limit ignored")
