"""Encoded rows check the fields used. Decoding validates before mutation."""

from std.testing import TestSuite, assert_equal, assert_raises, assert_true
from blazeseq.alignment import BAM
from blazeseq import (
    AlignmentRecord,
    BamReader,
    DecodedAlignment,
    Index,
    MemoryReader,
    SamReader,
)
from blazeseq.alignment import AlignmentTags
from test_boundaries import body, frame, header, member, put, reader

comptime SAM = "q\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\tNM:i:1"
comptime BAD = SAM + "\tNM:i:2\n"


def truncated() -> List[Byte]:
    var data = body()
    data.extend("NMC\x01XYi\x01".as_bytes())
    return data^


def mapped() -> List[Byte]:
    var data = body()
    for i in range(8):
        data[i] = 0
    data[14] = 0
    data[12] = 1
    data[16] = 2
    put(data, 32)  # 2M
    data.extend([0x12, 30, 31])
    return data^


def stream(data: List[Byte]) -> List[Byte]:
    var raw = header("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:r\tLN:100\n", 1)
    raw.extend(frame(data))
    raw.extend(frame(mapped()))
    return member(raw)


def test_bam_boundaries_are_eager() raises:
    for offset in [8, 12, 13, 16, 19]:
        var data = body()
        data[offset] = 255
        var r = reader(data)
        with assert_raises(contains="BAM"):
            _ = r.next_view()
        with assert_raises(contains="earlier failure"):
            _ = r.next_record()


def test_bam_field_independence_and_rollback() raises:
    # Each invalid field is in bounds. Unrelated accesses and encoding
    # remain usable before and after the reader moves to the next row.
    for offset in [0, 4, 20, 24, 32, 33, 34, 39, 40]:
        var data = mapped()
        data[offset] = 254
        if offset == 4:
            for i in range(5, 8):
                data[i] = 255
        var r = BamReader(MemoryReader(stream(data)), capacity=1)
        var row = r.next_view().value()
        assert_equal(String(row.sequence()), "AC")
        assert_equal(row.sequence_length(), 2)
        assert_equal(len(row.raw_tags()), 0)
        assert_true(not row.tag("NM"))
        assert_true(not row.flags().is_unmapped())
        if offset != 34:
            assert_equal(String(row.cigar().checked()), "2M")
        if offset < 39:
            assert_equal(len(row.quality()), 2)
        if offset != 0:
            assert_equal(String(row.reference_name()), "r")
        if offset == 0:
            with assert_raises(contains="reference ID"):
                _ = row.reference_id()
        elif offset == 4:
            with assert_raises(contains="position"):
                _ = row.position()
        elif offset == 20:
            with assert_raises(contains="reference ID"):
                _ = row.mate_reference_id()
        elif offset == 24:
            with assert_raises(contains="position"):
                _ = row.mate_position()
        elif offset == 32 or offset == 33:
            with assert_raises(contains="BAM"):
                _ = row.qname()
        elif offset == 34:
            with assert_raises(contains="opcode"):
                _ = row.aligned_pairs()
        else:
            with assert_raises(contains="quality"):
                _ = row.quality().checked()
        with assert_raises(contains="BAM"):
            row.validate()
        var saved = row.to_record()
        var replacement = DecodedAlignment()
        assert_true(r.read_into(replacement))
        assert_true(not r.next_view())
        with assert_raises(contains="BAM"):
            saved.validate()
        with assert_raises(contains="BAM"):
            replacement.replace(saved)
        assert_equal(String(replacement.cigar()), "2M")
        assert_equal(String(replacement.reference_name()), "r")
        assert_equal(replacement.phred(1), Byte(31))
        if offset == 0:
            with assert_raises(contains="reference ID"):
                _ = saved.reference_name()
            with assert_raises(contains="reference ID"):
                _ = saved.view().reference_id()
        elif offset == 4:
            with assert_raises(contains="position"):
                _ = saved.overlap_end()
        elif offset == 20:
            with assert_raises(contains="reference ID"):
                _ = saved.mate_reference_name()
        elif offset == 24:
            with assert_raises(contains="position"):
                _ = saved.mate_position()
        elif offset == 32 or offset == 33:
            with assert_raises(contains="BAM"):
                _ = saved.qname()
        elif offset == 34:
            with assert_raises(contains="opcode"):
                _ = saved.reference_span()
        else:
            with assert_raises(contains="quality"):
                _ = saved.phred(offset - 39)
        var direct = BamReader(MemoryReader(stream(data)), capacity=1)
        with assert_raises(contains="BAM"):
            _ = direct.read_into(replacement)
        assert_equal(replacement.phred(1), Byte(31))
        with assert_raises(contains="earlier failure"):
            _ = direct.next_view()


def test_cigar_consumers() raises:
    var data = mapped()
    data[34] = 16  # 1M with two stored bases
    var source = BamReader(MemoryReader(stream(data)))
    var saved = AlignmentRecord[BAM]()
    assert_true(source.read_into(saved))
    assert_equal(String(saved.sequence()), "AC")
    with assert_raises(contains="lengths differ"):
        _ = saved.cigar().checked()
    with assert_raises(contains="lengths differ"):
        _ = DecodedAlignment(saved)
    var builder = BamReader(MemoryReader(stream(data)))
    with assert_raises(contains="lengths differ"):
        _ = Index.build(builder)
    var good = BamReader(MemoryReader(stream(mapped())))
    var index = Index.build(good)
    var bad = BamReader(MemoryReader(stream(data)))
    var hits = bad.query(index, "r", 0, 1)
    with assert_raises(contains="lengths differ at virtual offset"):
        _ = hits.next_view()
    var b = BamReader(MemoryReader(stream(data)))
    var pileup = b^.pileup()
    with assert_raises(contains="lengths differ"):
        _ = pileup.next_column()


def test_missing_scores_and_pileup() raises:
    var data = mapped()
    data[39] = 255
    var b = BamReader(MemoryReader(stream(data)))
    var pileup = b^.pileup()
    with assert_raises(contains="missing BAM quality"):
        _ = pileup.next_column()
    data[40] = 255
    var r = BamReader(MemoryReader(stream(data)))
    var saved = AlignmentRecord[BAM]()
    assert_true(r.read_into(saved))
    assert_equal(len(saved.quality()), 0)
    var decoded = DecodedAlignment(saved)
    assert_equal(len(decoded.quality()), 0)
    assert_true(r.read_into(saved))
    assert_equal(saved.phred(1), Byte(31))


def test_late_bam_error() raises:
    var stream = header()
    stream.extend(frame(truncated()))
    stream.extend(frame(body()))
    var r = BamReader(MemoryReader(member(stream)), capacity=1)
    var view = r.next_view().value()
    assert_true(view.flags().is_unmapped())
    assert_equal(len(view.raw_tags()), 8)
    with assert_raises(contains="Truncated BAM tag payload"):
        _ = view.tag("NM")
    with assert_raises(contains="Truncated BAM tag payload"):
        _ = AlignmentTags(view.raw_tags(), True)
    var saved = view.to_record()
    r.next_view().value().validate()
    assert_true(not r.next_view())
    with assert_raises(contains="Truncated BAM tag payload"):
        saved.validate()
    with assert_raises(contains="Truncated BAM tag payload"):
        _ = saved.view().tags()
    with assert_raises(contains="Truncated BAM tag payload"):
        _ = DecodedAlignment(saved)


def test_failed_replacement() raises:
    var good = SamReader(MemoryReader(SAM))
    var dst = DecodedAlignment()
    assert_true(good.read_into(dst))
    var r = reader(truncated())
    var view = r.next_view().value()
    with assert_raises(contains="Truncated BAM tag"):
        dst.replace(view)
    var saved = AlignmentRecord(view)
    with assert_raises(contains="Truncated BAM tag"):
        dst.replace(saved)
    assert_equal(String(dst.qname()), "q")
    assert_equal(dst.tag("NM").value().as_int(), 1)


def test_sam_reuse_and_lookup() raises:
    var r = SamReader(MemoryReader(BAD + SAM), capacity=1)
    var saved = r.Record()
    assert_true(r.read_into(saved))
    assert_equal(String(saved.qname()), "q")
    with assert_raises(contains="Duplicate alignment tag"):
        _ = saved.tag("NM")
    with assert_raises(contains="Duplicate alignment tag"):
        _ = saved.tags()
    with assert_raises(contains="Duplicate alignment tag"):
        _ = DecodedAlignment(saved)
    assert_true(r.read_into(saved))
    saved.validate()
    var tags = saved.tags()
    assert_equal(tags.get("NM").value().as_int(), 1)
    assert_true(not tags.get("ZZ"))
    var decoded = DecodedAlignment(saved)
    var bad = SamReader(MemoryReader(BAD))
    with assert_raises(contains="Duplicate alignment tag"):
        _ = bad.read_into(decoded)
    assert_equal(decoded.tag("NM").value().as_int(), 1)
    with assert_raises(contains="earlier failure"):
        _ = bad.next_record()


def test_reader_error_context() raises:
    var stream = header()
    var good = body()
    good[32] = 65
    stream.extend(frame(good))
    var before = len(stream)
    stream.extend(frame(truncated()))
    var r = BamReader(MemoryReader(member(stream)), capacity=3)
    var dst = DecodedAlignment()
    assert_true(r.read_into(dst))
    try:
        _ = r.read_into(dst)
    except e:
        assert_equal(e.message, "Truncated BAM tag payload")
        assert_equal(e.record_number, 2)
        assert_equal(e.file_position, Int64(before))
        assert_equal(String(dst.qname()), "A")
        with assert_raises(contains="earlier failure"):
            _ = r.next_view()
        return
    raise Error("Decoded read accepted truncated tags")


def test_query_validation() raises:
    var stream = header("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:r\tLN:100\n", 1)
    stream.extend(frame(truncated()))
    var r = BamReader(MemoryReader(member(stream)))
    var idx = Index.build(r)
    var hits = r.query_unmapped(idx)
    var saved = hits.next_record()
    with assert_raises(contains="Truncated BAM tag"):
        saved.value().validate()
    var again = r.query_unmapped(idx)
    with assert_raises(contains="Truncated BAM tag"):
        _ = again.next_decoded()


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
