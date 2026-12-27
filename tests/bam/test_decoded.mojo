"""Ownership, reuse and logical field parity for DecodedAlignment."""

from std.testing import TestSuite, assert_equal, assert_raises, assert_true
from blazeseq import (
    BamRecord,
    BamReader,
    Index,
    SamReader,
    SamRecord,
    MemoryReader,
    DecodedAlignment,
    CigarKind,
    BgzfBackend,
)
from test_boundaries import body, reader, put

comptime ROOT = "tests/test_data/alignment/"


def check_pair(row: DecodedAlignment) raises:
    assert_equal(String(row.qname()), "pair1")
    assert_equal(String(row.reference_name()), "chr1")
    assert_equal(String(row.mate_reference_name()), "chr2")
    assert_equal(row.flags().bits, UInt16(97))
    assert_equal(row.reference_id().value(), 0)
    assert_equal(row.mate_reference_id().value(), 1)
    assert_equal(row.start().value(), 0)
    assert_equal(row.mate_start().value(), 10)
    assert_equal(row.start_position().value().get(), 1)
    assert_equal(row.mate_start_position().value().get(), 11)
    assert_equal(row.to_region().value().bounds.end(), 3)
    assert_equal(row.mapping_quality().value(), Byte(60))
    assert_equal(row.template_length(), -17)
    assert_equal(String(row.sequence()), "ACGTN")
    assert_equal(row.sequence_length(), 5)
    assert_equal(String(row.quality()), "!+5?I")
    assert_equal(row.phred(4), Byte(40))
    assert_equal(String(row.cigar()), "1S2M1I1M")
    assert_equal(row.cigar()[1].length, 2)
    assert_equal(row.cigar()[2].kind, CigarKind.INSERTION)
    assert_equal(row.query_length(), 5)
    assert_equal(row.reference_span(), 3)
    assert_equal(row.interval().value().end(), 3)
    assert_equal(row.overlap_end().value(), 3)
    assert_equal(len(row.tags()), 3)
    var names = String()
    for field in row.tags():
        names.write(field.name())
    assert_equal(names, "NMZZXY")
    assert_equal(row.tag("NM").value().as_int(), 1)
    assert_equal(String(row.tag("ZZ").value().as_string()), "a b")
    var tag = row.tag("XY").value()
    assert_equal(String(tag.kind()), "B")
    assert_equal(String(tag.subtype()), "s")
    var values = tag.as_array[DType.int16]()
    assert_equal(len(values), 2)
    assert_equal(values[0], Int16(-2))
    assert_equal(values[1], Int16(7))
    with assert_raises(contains="dtype"):
        _ = tag.as_array[DType.uint16]()
    with assert_raises(contains="integer"):
        _ = tag.as_int()
    with assert_raises(contains="name"):
        _ = row.tag("1")
    assert_true(not row.tag("nm"))


def check_missing(row: DecodedAlignment) raises:
    assert_true(row.flags().is_unmapped())
    assert_true(not row.reference_id())
    assert_true(not row.mate_reference_id())
    assert_true(not row.mapping_quality())
    assert_true(not row.start())
    assert_true(not row.mate_start())
    assert_true(not row.interval())
    assert_true(not row.overlap_end())
    assert_equal(row.template_length(), 0)
    assert_equal(String(row.reference_name()), "")
    assert_equal(String(row.mate_reference_name()), "")
    assert_equal(len(row.sequence()), 0)
    assert_equal(len(row.quality()), 0)
    assert_equal(len(row.cigar()), 0)
    assert_equal(len(row.tags()), 0)
    assert_true(not row.tag("XY"))
    with assert_raises():
        _ = row.cigar()[0]
    with assert_raises():
        _ = row.phred(0)


def test_sam_conversions() raises:
    var sam = SamReader(ROOT + "reads.sam")
    var row = sam.next_view().value()
    check_pair(DecodedAlignment(row))
    var retained = row.to_record()
    var expected = len(row._data)
    var dst = SamRecord()
    for _ in range(5):
        assert_equal(len(retained._data), expected)
        assert_equal(len(retained.view()._data), len(row._data))
        assert_equal(len(retained.raw_tags()), len(row.raw_tags()))
        dst.replace(retained)
        var copied = SamRecord(dst)
        retained = copied^
    var decoded = DecodedAlignment(retained)
    dst.replace(row)
    retained.replace(SamRecord())
    check_pair(decoded)
    check_pair(DecodedAlignment(dst))
    check_missing(DecodedAlignment(retained))


def test_bam_conversions() raises:
    var bam = BamReader(ROOT + "reads.bam")
    var row = bam.next_view().value()
    check_pair(DecodedAlignment(row))
    var retained = row.to_record()
    var expected = (
        len(row._data)
        + row.reference_name().byte_length()
        + row.mate_reference_name().byte_length()
    )
    var dst = BamRecord()
    for _ in range(5):
        assert_equal(len(retained._data), expected)
        assert_equal(len(retained.view()._data), len(row._data))
        assert_equal(len(retained.raw_tags()), len(row.raw_tags()))
        dst.replace(retained)
        var copied = BamRecord(dst)
        retained = copied^
    var decoded = DecodedAlignment(retained)
    dst.replace(row)
    retained.replace(BamRecord())
    check_pair(decoded)
    check_pair(DecodedAlignment(dst))
    check_missing(DecodedAlignment(retained))

    var missing = bam.next_view().value().to_record()
    check_missing(DecodedAlignment(missing))
    var placed = bam.next_view().value().to_record()
    var copied = BamRecord(placed)
    assert_equal(len(copied._data), len(placed._data))
    assert_equal(String(copied.reference_name()), "chr1")
    assert_equal(String(copied.mate_reference_name()), "")
    assert_equal(len(copied.raw_tags()), 0)


def test_reuse_and_eof() raises:
    var row = DecodedAlignment()
    check_missing(row)
    for codec in [BgzfBackend.libdeflate, BgzfBackend.zlib]:
        var bam = BamReader(
            ROOT + "reads.bam", backend=codec, capacity=1, workers=2
        )
        var sam = SamReader(ROOT + "reads.sam.gz", capacity=1)
        assert_true(bam.read_into(row))
        check_pair(row)
        var address = Int(
            row.tag("XY").value().as_array[DType.int16]().unsafe_ptr()
        )
        assert_true(sam.read_into(row))
        check_pair(row)
        assert_equal(
            Int(row.tag("XY").value().as_array[DType.int16]().unsafe_ptr()),
            address,
        )
        assert_true(bam.read_into(row))
        check_missing(row)
        assert_equal(String(row.qname()), "missing")
        assert_true(sam.read_into(row))
        check_missing(row)
        assert_true(sam.read_into(row))
        assert_true(not sam.read_into(row))
        assert_equal(String(row.qname()), "placed")
        assert_true(bam.read_into(row))
        assert_true(not bam.read_into(row))
        assert_equal(row.overlap_end().value(), 100)
        assert_equal(String(row.sequence()), "ACMGRSVTWYHKDBN")
        assert_equal(len(row.quality()), 0)
        assert_true(not bam.next_decoded())


def retained() raises -> DecodedAlignment:
    var r = BamReader(ROOT + "reads.bam", capacity=1)
    var result = r.next_decoded()
    _ = r.next_view()
    return result.take()


def test_independent_owners() raises:
    var saved = retained()
    check_pair(saved)
    var owners = List[DecodedAlignment]()
    var r = SamReader(ROOT + "reads.sam", capacity=1)
    for var row in r.decoded_records():
        owners.append(row^)
    assert_equal(len(owners), 3)
    check_pair(owners[0])
    check_missing(owners[1])
    var bam = BamReader(ROOT + "reads.bam")
    var encoded = bam.next_record()
    saved.replace(encoded.value())
    check_pair(saved)


def test_parse_error_preserves_owner() raises:
    var row = retained()
    var bad = SamReader(MemoryReader("broken\t0\n"))
    with assert_raises():
        _ = bad.read_into(row)
    check_pair(row)
    var bam = BamReader(ROOT + "truncated.bam", capacity=1)
    _ = bam.next_view()
    _ = bam.next_view()
    with assert_raises():
        _ = bam.read_into(row)
    check_pair(row)


def test_indexed() raises:
    var r = BamReader(ROOT + "indexed.bam")
    var idx = Index.discover(ROOT + "indexed.bam")
    var q = r.query(idx, "chr1", 0, 5)
    var row = DecodedAlignment()
    assert_true(q.read_into(row))
    assert_equal(String(row.qname()), "one")
    var saved = q.next_decoded()
    assert_true(not q.read_into(row))
    assert_equal(String(row.qname()), "one")
    var views = r.query(idx, "chr1", 0, 5)
    for hit in views.views():
        assert_equal(String(hit.qname()), "one")
        break
    assert_equal(String(views.next_view().value().qname()), "two")
    var hits = r.query(idx, "chr1", 0, 5)
    var encoded = BamRecord()
    assert_true(hits.read_into(encoded))
    assert_equal(String(encoded.qname()), "one")
    for hit in hits.records():
        assert_equal(String(hit.qname()), "two")
        row.replace(hit)
    assert_equal(String(row.qname()), "two")
    assert_true(not hits.read_into(encoded))
    assert_equal(String(encoded.qname()), "one")
    var tail = r.query_unmapped(idx)
    var n = 0
    for hit in tail.decoded_records():
        assert_equal(String(hit.qname()), "tail")
        n += 1
    assert_equal(n, 1)
    assert_equal(String(saved.value().qname()), "two")


def test_edge_records() raises:
    var bam = BamReader(ROOT + "edges.bam", capacity=1)
    var row = DecodedAlignment()
    assert_true(bam.read_into(row))
    assert_equal(String(row.qname()).byte_length(), 254)
    assert_equal(row.flags().bits, UInt16(3153))
    assert_equal(row.template_length(), -2147483648)
    assert_equal(len(row.cigar()), 10)
    assert_equal(row.reference_span(), 18)
    assert_equal(row.query_length(), 16)
    assert_equal(String(row.sequence()), "=ACMGRSVTWYHKDBN")
    assert_equal(String(row.quality()), "!~~~~~~~~~~~~~~!")
    assert_equal(row.mapping_quality().value(), Byte(254))
    assert_equal(len(row.tags()), 3)
    assert_equal(
        row.tag("X0").value().as_array[DType.uint32]()[1], UInt32(4294967295)
    )
    assert_true(bam.read_into(row))
    assert_equal(String(row.qname()), "inline")
    assert_equal(row.flags().bits, UInt16(256))
    assert_equal(row.template_length(), 2147483647)
    assert_equal(len(row.cigar()), 65535)
    assert_equal(row.reference_span(), 32768)
    assert_equal(row.query_length(), 65535)
    assert_equal(row.sequence_length(), 65535)
    assert_equal(len(row.quality()), 0)
    assert_equal(row.mapping_quality().value(), Byte(0))
    assert_equal(len(row.tags()), 0)


def test_long_cigar() raises:
    var r = BamReader(ROOT + "long.bam", capacity=1)
    var row = DecodedAlignment()
    assert_true(r.read_into(row))
    assert_equal(len(row.cigar()), 65536)
    assert_equal(row.cigar()[65535].kind, CigarKind.INSERTION)
    assert_equal(row.query_length(), 65536)
    assert_equal(row.reference_span(), 32768)
    assert_true(not row.tag("CG"))
    var source = BamReader(ROOT + "long.bam", capacity=1)
    var encoded = source.next_view().value().to_record()
    var copied = encoded.view().to_record()
    assert_equal(len(copied._data), len(encoded._data))
    assert_true(Bool(copied.tag("CG")))
    var decoded = DecodedAlignment(copied)
    assert_equal(len(decoded.cigar()), 65536)
    assert_true(not decoded.tag("CG"))
    var data = body()
    data.extend("CGBI".as_bytes())
    put(data, 1)
    put(data, 16)
    var ordinary = reader(data)
    assert_true(ordinary.read_into(row))
    assert_equal(row.tag("CG").value().as_array[DType.uint32]()[0], UInt32(16))


def test_multiple_arrays() raises:
    var sam = SamReader(
        MemoryReader(
            "q\t16\tref\t1\t255\t2M\t=\t9\t0\tGA\t~!\tXA:B:i,1,2\tXB:B:i,-1,3\tXE:B:i\tZZ:Z:\n"
        )
    )
    var row = DecodedAlignment()
    assert_true(sam.read_into(row))
    assert_equal(String(row.mate_reference_name()), "ref")
    assert_equal(String(row.sequence()), "GA")
    assert_equal(row.phred(0), Byte(93))
    assert_equal(row.tag("XA").value().as_array[DType.int32]()[1], Int32(2))
    assert_equal(row.tag("XB").value().as_array[DType.int32]()[0], Int32(-1))
    assert_equal(len(row.tag("XE").value().as_array[DType.int32]()), 0)
    assert_equal(String(row.tag("ZZ").value().as_string()), "")


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
