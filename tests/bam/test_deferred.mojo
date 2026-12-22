"""Encoded rows can defer auxiliary checks without exposing unchecked tags."""

from std.testing import TestSuite, assert_equal, assert_raises, assert_true
from blazeseq import (
    AlignmentRecord,
    BamReader,
    DecodedAlignment,
    Index,
    MemoryReader,
    SamReader,
)
from blazeseq.alignment import AlignmentTags
from test_boundaries import body, frame, header, member, reader

comptime SAM = "q\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\tNM:i:1"
comptime BAD = SAM + "\tNM:i:2\n"


def truncated() -> List[Byte]:
    var data = body()
    data.extend("NMC\x01XYi\x01".as_bytes())
    return data^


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
    var saved = AlignmentRecord()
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
