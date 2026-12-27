"""Checked SAM/BAM serialization and explicit validated passthrough."""
from std.testing import TestSuite, assert_equal, assert_raises, assert_true
from blazeseq import (
    AlignmentHeader,
    BamReader,
    BamWriter,
    SamReader,
    SamWriter,
    MemoryReader,
    DecodedAlignment,
    Position,
    BgzfReader,
    open_writer,
    IndexFormat,
)
from test_boundaries import header, member

comptime ROOT = "tests/test_data/alignment/"
comptime HD = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:r\tLN:100\n"


def test_header() raises:
    var h = AlignmentHeader.parse("@CO\tbefore\r\n")
    h.set_version(1, 6)
    h.set_field(0, "SO", "coordinate")
    h.add_reference("r", 100)
    h.set_reference_field("r", "LN", "101")
    h.remove_reference("r")
    h.add_reference("r", 100)
    h.add_program("p", version="2")
    h.add_read_group("g", sample="person")
    var other = h.copy()
    other.replace_line(2, "@RG\tID:x")
    other.remove_line(3)
    assert_true(Bool(h.program("p")))
    assert_true(not other.program("p"))
    assert_true(Bool(other.read_group("x")))
    with assert_raises(contains="Duplicate"):
        h.add_reference("r", 2)
    assert_equal(h.reference_count(), 1)
    var data = List[Byte]()
    with SamWriter(data, h) as w:
        w.flush()
    assert_equal(
        String(from_utf8=data[:]),
        String(HD) + "@RG\tID:g\tSM:person\n@PG\tID:p\tVN:2\n@CO\tbefore\n",
    )
    var r = BamReader(MemoryReader(member(header("", 1))))
    assert_equal(
        String(from_utf8=r.header().sam_bytes()[:]), "@SQ\tSN:r\tLN:100\n"
    )


def test_edit_and_recover() raises:
    var h = AlignmentHeader.parse(HD)
    h.add_reference("s", 200)
    var row = DecodedAlignment()
    row.set_reference(h, "r")
    row.set_mate_reference(h, 0)
    row.set_reference(h, 1)
    with assert_raises(contains="Unknown"):
        row.set_reference(h, "absent")
    assert_equal(String(row.reference_name()), "s")
    assert_equal(String(row.mate_reference_name()), "r")
    row.set_position(Position(2))
    row.set_mate_position(Position(1))
    row.set_flags(1)
    row.set_qname("read")
    row.set_mapping_quality(30)
    row.set_template_length(-1)
    row.set_tag("NM", 1)
    row.set_tag("ZZ", "text")
    var items: List[Int32] = [-1, 7]
    row.set_tag("AB", items)
    row.set_tag("NM", 2)
    row.remove_tag("ZZ")
    row.set_sequence("AC")
    row.set_quality([30, 31])
    row.set_cigar("2M")
    var data = List[Byte]()
    with BamWriter(data, h, workers=3) as w:
        w.write(row)
        row.set_sequence("A")
        with assert_raises(contains="QUAL"):
            w.write(row)
        row.set_quality([20])
        with assert_raises(contains="CIGAR"):
            w.write(row)
        row.set_cigar("1M")
        w.write(row)
    var r = BamReader(MemoryReader(data^))
    var first = r.next_view().value().to_record()
    assert_equal(String(first.sequence()), "AC")
    assert_equal(first.tag("NM").value().as_int(), 2)
    assert_true(not first.tag("ZZ"))
    assert_equal(String(r.next_view().value().to_record().sequence()), "A")
    assert_true(not r.next_view())


def test_input_matrix() raises:
    var input = SamReader(ROOT + "reads.sam")
    var b = BamReader(ROOT + "reads.bam")
    var data = List[Byte]()
    var text = List[Byte]()
    with SamWriter(text, b.header()) as sw:
        with BamWriter(data, b.header()) as bw:
            var s = input.next_view().value()
            var v = b.next_view().value()
            var so = s.to_record()
            var bo = v.to_record()
            var d = DecodedAlignment(v)
            sw.write(s)
            sw.write(so)
            sw.write(v)
            sw.write(bo)
            sw.write(d)
            bw.write(s)
            bw.write(so)
            bw.write(v)
            bw.write(bo)
            bw.write(d)
            sw.write_raw(so)
            bw.write_raw(bo)
            with assert_raises(contains="raw BAM"):
                sw.write_raw(v)
            for batch in BamReader(ROOT + "reads.bam").decoded_batches():
                sw.write(batch[0])
                bw.write(batch[0])
                break
    var sr = SamReader(MemoryReader(text^))
    var br = BamReader(MemoryReader(data^))
    for _ in range(7):
        var a = sr.next_view().value().to_record()
        var z = br.next_view().value().to_record()
        assert_equal(String(a), String(z))
        assert_equal(String(z.qname()), "pair1")
    assert_true(not sr.next_view())
    assert_true(not br.next_view())


def test_deferred_and_raw() raises:
    var line = String("q\t004\t*\t0\t255\t*\t*\t0\t0\t*\t*")
    var r = SamReader(MemoryReader(line + "\n" + line + "\tNM:i:x\n"))
    var data = List[Byte]()
    with SamWriter(data, r.header()) as w:
        w.write_raw(r.next_view().value())
        var bad = r.next_view().value()
        with assert_raises():
            w.write_raw(bad)
        with assert_raises():
            w.write(bad)
        w.write(DecodedAlignment())
    assert_equal(
        String(from_utf8=data[:]),
        line + "\n*\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*\n",
    )


def test_long_and_parallel() raises:
    var input = BamReader(ROOT + "long.bam")
    var data = List[Byte]()
    with BamWriter(data, input.header(), workers=3) as w:
        var v = input.next_view().value()
        w.write(v)
        w.flush()
        w.write_raw(v)
    var r = BamReader(MemoryReader(data^))
    for _ in range(2):
        var row = r.next_view().value()
        row.validate()
        assert_equal(len(row.cigar()), 65536)
    assert_true(not r.next_view())


def test_reject_paths() raises:
    var h = AlignmentHeader.parse(HD)
    with assert_raises(contains="Expected"):
        _ = open_writer("does-not-exist.bam.gz", h)
    h.add_reference("long", 536870913)
    with assert_raises(contains="BAI"):
        _ = BamWriter("does-not-exist.bam", h, index=True, index_format=.bai)


def test_index_recovery() raises:
    from std.os import remove
    from std.pathlib import Path
    from blazeseq import Index

    var path = String("tests/test_data/writer-index-test.bam")
    var h = AlignmentHeader.parse(HD)
    var row = DecodedAlignment()
    row.set_reference(h, 0)
    row.set_flags(0)
    row.set_cigar("1M")
    row.set_sequence("C")
    for fmt in [IndexFormat.bai, IndexFormat.csi]:
        var suffix = String(".csi" if fmt == IndexFormat.csi else ".bai")
        with open_writer(
            Path(path), h, workers=4, index=True, index_format=fmt
        ) as w:
            row.set_position(Position(2))
            w.write(row)
            row.set_position(Position(1))
            with assert_raises(contains="order"):
                w.write(row)
            row.set_position(Position(3))
            for _ in range(8000):
                w.write(row)
            w.flush()
            w.write(DecodedAlignment())
            with assert_raises(contains="order"):
                w.write(row)
        var idx = Index(path + suffix)
        assert_equal(idx.metadata(0).value().mapped, 8001)
        assert_equal(idx.unplaced_count().value(), 1)
        var expected = Index.build(path, format=fmt)
        assert_equal(
            expected.metadata(0).value().start.packed,
            idx.metadata(0).value().start.packed,
        )
        assert_equal(
            expected.metadata(0).value().end.packed,
            idx.metadata(0).value().end.packed,
        )
        remove(path + suffix)
    remove(path)


def test_compressed_sam_and_borrowed_file() raises:
    from std.os import remove

    var path = String("tests/test_data/writer-scope-test.sam.bgz")
    var h = AlignmentHeader.parse(HD)
    with open(path, "w") as file:
        with SamWriter(file, h, bgzf=True, workers=2) as w:
            w.write(DecodedAlignment())
    from blazeseq.io import FileReader
    from std.pathlib import Path

    var r = SamReader(BgzfReader(FileReader(Path(path))))
    assert_true(Bool(r.next_view()))
    assert_true(not r.next_view())
    remove(path)


def test_bad_bam_tag() raises:
    from test_boundaries import body, reader

    var bad = body()
    bad.extend(StringSpan("NMi").as_bytes())
    var input = reader(bad)
    var data = List[Byte]()
    with BamWriter(data, input.header()) as w:
        var row = input.next_view().value()
        with assert_raises():
            w.write_raw(row)
        with assert_raises():
            w.write(row)
        w.write(DecodedAlignment())
    var reopened = BamReader(MemoryReader(data^))
    assert_true(Bool(reopened.next_view()))
    assert_true(not reopened.next_view())


def test_logical_batch_output() raises:
    var text = String(HD) + "a\t0\tr\t1\t60\t2M\t*\t0\t0\tAC\t!I\tNM:i:1\n"
    var stream = SamReader(MemoryReader(text.copy())).batches()
    var first = stream.next_batch()
    var data = List[Byte]()
    with BamWriter(data, stream.header()) as writer:
        writer.write(first.value())
    var binary = BamReader(MemoryReader(data^)).batches()
    var src = binary.next_batch()
    var result = List[Byte]()
    with SamWriter(result, binary.header()) as writer:
        writer.write(src.value())
        writer.write(src.value().decode())
    var check = SamReader(MemoryReader(result^))
    for _ in range(2):
        var next = check.next_record()
        assert_equal(String(next.value().qname()), "a")
        assert_equal(next.value().tag("NM").value().as_int(), 1)
    assert_true(not check.next_record())


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
