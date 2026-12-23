from compare import compare
from blazeseq.alignment import BAM
from blazeseq import (
    SamReader,
    BamReader,
    BgzfBackend,
    AlignmentRecord,
    MemoryReader,
)
from std.testing import TestSuite, assert_equal, assert_true, assert_raises

comptime ROOT = "tests/test_data/alignment/"


def test_parity() raises:
    for mode in [BgzfBackend.libdeflate, BgzfBackend.zlib]:
        for size in [1, 3, 4, 11, 23, 32, 100, 4096]:
            assert_equal(
                compare(ROOT + "reads.bam", ROOT + "reads.sam.gz", size, mode),
                3,
            )


def test_backend_selection() raises:
    var default_reader = BamReader(ROOT + "reads.bam")
    assert_true(default_reader.backend() == BgzfBackend.libdeflate)
    for mode in [BgzfBackend.libdeflate, BgzfBackend.zlib]:
        var r = BamReader(ROOT + "long.bam", backend=mode, capacity=1)
        assert_true(r.backend() == mode)
        assert_equal(len(r.next_view().value().cigar()), 65536)
        assert_true(not r.next_view())
        assert_true(not r.missing_eof_marker())
        var f = open(ROOT + "truncated.bam", "r")
        var source = BamReader(MemoryReader(f.read_bytes()), backend=mode)
        assert_true(source.backend() == mode)
        var record = AlignmentRecord[BAM]()
        assert_true(source.read_into(record))
        assert_true(source.read_into(record))
        with assert_raises():
            _ = source.read_into(record)
        assert_equal(String(record.qname()), "missing")
        with assert_raises():
            _ = source.next_view()
        with assert_raises(contains="Conflicting"):
            _ = BamReader(ROOT + "conflict.bam", backend=mode)


def retained() raises -> AlignmentRecord[BAM]:
    var r = BamReader(ROOT + "reads.bam")
    var record = r.next_record()
    return record.take()


def test_owner() raises:
    var record = retained()
    var row = record.view()
    assert_equal(String(row.sequence()), "ACGTN")
    assert_equal(String(row.quality().checked()), "!+5?I")
    assert_equal(String(row.cigar().checked()), "1S2M1I1M")
    assert_equal(String(row.reference_name()), "chr1")
    assert_equal(String(row.mate_reference_name()), "chr2")
    assert_equal(row.reference_id().value(), 0)
    assert_equal(row.mate_reference_id().value(), 1)
    assert_true(row.is_bam())
    assert_true(len(row.raw_tags()) > 0)
    var r = SamReader(ROOT + "reads.sam")
    var sam_record = r.Record()
    assert_true(r.read_into(sam_record))
    assert_true(not sam_record.is_bam())
    assert_equal(String(sam_record.sequence()), "ACGTN")


def test_iteration() raises:
    var f = open(ROOT + "reads.bam", "r")
    var r = BamReader(MemoryReader(f.read_bytes()))
    var count = 0
    for row in r.views():
        assert_equal(String(row.qname()), "pair1")
        break
    for rec in r.records():
        count += 1
        assert_true(rec.flags().is_unmapped())
    assert_equal(count, 2)


def test_errors() raises:
    with assert_raises(contains="Conflicting"):
        _ = BamReader(ROOT + "conflict.bam")
    var r = BamReader(ROOT + "truncated.bam")
    var record = AlignmentRecord[BAM]()
    assert_true(r.read_into(record))
    assert_true(r.read_into(record))
    try:
        _ = r.read_into(record)
    except err:
        assert_equal(err.record_number, 3)
        assert_equal(String(record.qname()), "missing")
        return
    raise Error("Missing truncation error")


def check_alternating(cigar: String, count: Int) raises:
    var data = cigar.as_bytes()
    assert_equal(len(data), 2 * count)
    for i in range(count):
        assert_equal(data[2 * i], Byte(49))  # length 1
        assert_equal(data[2 * i + 1], Byte(77 if i % 2 == 0 else 73))  # M/I


def test_samtools_limits_and_retention() raises:
    var r = BamReader(ROOT + "edges.bam", capacity=1)
    var first = r.next_view().value().to_record()
    var second = AlignmentRecord[BAM]()
    assert_true(r.read_into(second))
    assert_true(not r.read_into(second))
    # The first owner must survive growth for the second record and EOF.
    var row = first.view()
    assert_equal(String(row.qname()).byte_length(), 254)
    assert_equal(row.flags().bits, UInt16(3153))
    assert_true(row.flags().is_paired())
    assert_true(row.flags().is_reverse())
    assert_true(row.flags().is_duplicate())
    assert_true(row.flags().is_supplementary())
    assert_true(not row.flags().is_primary())
    assert_true(not row.flags().is_secondary())
    assert_equal(String(row.reference_name()), "ref")
    assert_equal(String(row.mate_reference_name()), "ref")
    assert_equal(row.position().value(), 0)
    assert_equal(row.mate_position().value(), 99999)
    assert_equal(row.mapping_quality().value(), Byte(254))
    assert_equal(row.template_length(), -2147483648)
    assert_equal(String(row.cigar().checked()), "1H2S3M1I2D3N1P4=6X1H")
    assert_equal(String(row.sequence()), "=ACMGRSVTWYHKDBN")
    assert_equal(String(row.quality().checked()), "!~~~~~~~~~~~~~~!")
    assert_equal(len(row.raw_tags()), 28)
    var inline_row = second.view()
    assert_true(inline_row.flags().is_secondary())
    assert_true(not inline_row.flags().is_primary())
    assert_equal(inline_row.mapping_quality().value(), Byte(0))
    assert_equal(inline_row.template_length(), 2147483647)
    assert_equal(inline_row.sequence_length(), 65535)
    assert_equal(inline_row.sequence()[65534], Byte(67))
    assert_equal(len(inline_row.quality()), 0)
    assert_equal(len(inline_row.raw_tags()), 0)
    check_alternating(String(inline_row.cigar().checked()), 65535)


def test_long_cigar() raises:
    var r = BamReader(ROOT + "long.bam", capacity=32)
    var row = r.next_view().value()
    assert_equal(row.sequence_length(), 65536)
    check_alternating(String(row.cigar().checked()), 65536)
    assert_true(not r.next_view())
    var limited = BamReader(ROOT + "long.bam", capacity=32, max_capacity=65536)
    try:
        _ = limited.next_view()
    except e:
        assert_equal(e.record_number, 1)
        return
    raise Error("Record size limit ignored")


def test_alignment_iterators() raises:
    var bam = BamReader(ROOT + "reads.bam", capacity=1)
    var sam = SamReader(ROOT + "reads.sam.gz", capacity=1)
    var count = 0
    for i, row in bam.views().enumerate(start=1):
        assert_equal(i, count + 1)
        assert_equal(
            String(row.qname()), String(sam.next_view().value().qname())
        )
        count += 1
    assert_equal(count, 3)
    var text = SamReader(ROOT + "reads.sam", capacity=1)
    var binary = BamReader(ROOT + "reads.bam", capacity=1)
    count = 0
    for i, row in text.views().enumerate():
        assert_equal(i, count)
        assert_equal(row.flags().bits, binary.next_view().value().flags().bits)
        count += 1
    assert_equal(count, 3)
    var a = BamReader(ROOT + "reads.bam", capacity=1)
    var b = SamReader(ROOT + "reads.sam", capacity=1)
    var saved = List[AlignmentRecord[BAM]]()
    for rec in a.records():
        saved.append(rec^)
    count = 0
    for i, rec in enumerate(b.records()):
        assert_equal(String(rec.qname()), String(saved[i].qname()))
        count += 1
    assert_equal(count, 3)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
