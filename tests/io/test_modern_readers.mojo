"""Cross-format regression tests for checked reads and lazy access."""

from std.testing import assert_equal, assert_true, assert_raises, TestSuite
from blazeseq import (
    BedReader,
    FaiReader,
    FastaReader,
    MemoryReader,
    Gff3Reader,
    GtfReader,
    DelimitedReader,
    DelimitedRecord,
)


def test_delimited_spill_and_reuse() raises:
    for n in range(31, 67):
        var line = String("x,") * (n - 1) + "last"
        var reader = DelimitedReader[MemoryReader, MAX=32](
            MemoryReader(line + "\r\n" + line + "\nshort"),
            delimiter=44,
            has_header=True,
            capacity=4,
        )
        var dst = DelimitedRecord[32]()
        assert_equal(len(reader.header().value()), n)
        assert_true(reader.read_into(dst))
        assert_equal(dst[n - 1].to_string(), "last")
        assert_equal(String(dst), line)
        with assert_raises(contains="inconsistent"):
            _ = reader.read_into(dst)
        assert_equal(String(dst), line)
        with assert_raises():
            _ = reader.next_view()


def test_bed_width_metadata_and_lazy_fields() raises:
    var r = BedReader[3, MemoryReader](
        MemoryReader(
            "browser position x:1-3\ntrack"
            " name=x\ntrack\t0\t1\tfoo\nbrowser\t1\t2"
        )
    )
    var row = r.next_view().value().copy()
    assert_equal(len(row.extra(0).value()), 3)
    assert_equal(String(row.to_record()), "track\t0\t1\tfoo\n")
    with assert_raises():
        _ = r.next_view()
    var flexible = BedReader[3, MemoryReader, flexible=True](
        MemoryReader("a  0 1\nb 1 2 extra\n")
    )
    assert_true(flexible.next_record())
    assert_true(flexible.next_record())
    assert_true(not flexible.next_record())
    var bad = BedReader[6, MemoryReader](MemoryReader("a\t1\t2\tx\t1001\t+"))
    var v = bad.next_view().value().copy()
    with assert_raises():
        _ = v.score()
    with assert_raises():
        v.validate()
    var blocks = BedReader[12, MemoryReader](
        MemoryReader("a\t0\t10\tx\t10\t+\t0\t10\t0\t2\t3,4,\t0,6,")
    )
    assert_equal(len(blocks.next_view().value().blocks()[0]), 2)


def test_overflow_is_lazy() raises:
    var big = "18446744073709551616"
    var b = BedReader[3, MemoryReader](MemoryReader("a\t0\t" + big))
    var v = b.next_view().value().copy()
    with assert_raises(contains="overflow"):
        v.validate()
    var f = FaiReader(MemoryReader("a\t9223372036854775808\t0\t1\t2"))
    var fv = f.next_view().value().copy()
    with assert_raises(contains="overflow"):
        _ = fv.length()
    var line = "x\t.\tgene\t1\t" + big + "\t.\t+\t.\t."
    var g = Gff3Reader(MemoryReader(line))
    var t = GtfReader(MemoryReader(line))
    var gv = g.next_view().value().copy()
    var tv = t.next_view().value().copy()
    with assert_raises(contains="overflow"):
        _ = gv.end()
    with assert_raises(contains="overflow"):
        _ = tv.to_record()


def test_annotation_cursors_and_stops() raises:
    var prefix = "x\t.\tgene\t1\t2\t.\t+\t.\t"
    var g = Gff3Reader(
        MemoryReader(
            "##FASTAX\n"
            + prefix
            + "ID=a%2Cb;Parent=c,d;Parent=e;bad\n##FASTA\n>x\nA\n"
        )
    )
    var a = g.next_view().value().attributes()
    assert_equal(a.get("ID").value().to_string(), "a,b")
    var cursor = a.items()
    assert_equal(cursor.next_item().value()[1].to_string(), "a,b")
    var values = a.get_all("Parent")
    for value in ["c", "d", "e"]:
        assert_equal(values.next_value().value().to_string(), value)
    with assert_raises():
        _ = values.next_value()
    with assert_raises():
        _ = a.to_owned()
    assert_true(not g.next_view())
    assert_true(not g.next_view())
    var implied = Gff3Reader(MemoryReader(">x\nA\n"))
    assert_true(not implied.next_record())
    var t = GtfReader(
        MemoryReader(prefix + 'gene_id   "g"; tag "a";tag "b"; broken')
    )
    var attrs = t.next_view().value().attributes()
    assert_equal(attrs.get("gene_id").value().to_string(), "g")
    var tags = attrs.get_all("tag")
    assert_equal(tags.next_value().value().to_string(), "a")
    assert_equal(tags.next_value().value().to_string(), "b")
    with assert_raises():
        _ = attrs.to_owned()
    var strict = GtfReader[MemoryReader, strict=True](
        MemoryReader(prefix + 'gene_id "g";')
    )
    with assert_raises():
        _ = strict.next_record()


def test_fasta_stream() raises:
    var r = FastaReader(
        MemoryReader(">x\r\n" + String("A") * 41 + "\r\n>y\nTT\n>z\nGG"),
        capacity=4,
        max_capacity=8,
    )
    assert_equal(String(r.next_header().value()), "x")
    with assert_raises(contains="skip_sequence"):
        _ = r.next_header()
    var size = 0
    while True:
        var chunk = r.next_chunk()
        if not chunk:
            break
        assert_true(len(chunk.value()) <= 8)
        size += len(chunk.value())
    assert_equal(size, 41)
    assert_equal(String(r.next_header().value()), "y")
    r.skip_sequence()
    assert_equal(String(r.next_view().value().sequence()), "GG")
    assert_true(not r.next_header())


def test_annotation_roundtrip_and_phase() raises:
    var prefix = "x%20y\t.\tCDS\t1\t2\t.\t+\t0\t"
    var g = Gff3Reader(
        MemoryReader(prefix + "ID=a%2Cb;Note=x%3By%25;Parent=a,b")
    )
    var row = g.next_record()
    var parsed = Gff3Reader(MemoryReader(String(row.value())))
    var owned = parsed.next_record()
    assert_equal(owned.value().get_attribute("ID").value().to_string(), "a,b")
    assert_equal(
        owned.value().get_attribute("Note").value().to_string(), "x;y%"
    )
    assert_equal(owned.value().Phase.value(), Byte(0))
    var bad = Gff3Reader(MemoryReader("x\t.\tCDS\t1\t2\t.\t+\t.\t."))
    with assert_raises():
        _ = bad.next_record()
    var missing = Gff3Reader[MemoryReader, strict=True](MemoryReader(""))
    with assert_raises():
        _ = missing.next_record()
    var t = GtfReader(MemoryReader(prefix + 'gene_id "x"; tag "a;b"; tag "z";'))
    var first = t.next_record()
    var again = GtfReader(MemoryReader(String(first.value())))
    var final = again.next_record()
    assert_true(not final.value().get_attribute("transcript_id"))
    assert_equal(len(final.value().get_all_attributes("tag")), 2)


def test_fai_samtools_and_atomic_reuse() raises:
    # samtools 1.9 faidx, CRLF sequence lines of two bases each.
    var f = FaiReader(
        MemoryReader("a\t4\t9\t2\t4\nb\t2\t21\t2\t4\n"), capacity=3
    )
    var rows = f.collect()
    assert_equal(len(rows), 2)
    for i in range(2):
        assert_equal(rows[i].name(), "a" if i == 0 else "b")
        assert_equal(rows[i].length(), Int64(4 - 2 * i))
        assert_equal(rows[i].offset(), Int64(9 + 12 * i))
        assert_equal(rows[i].line_bases(), Int64(2))
        assert_equal(rows[i].line_width(), Int64(4))
        assert_true(not rows[i].qual_offset())
    assert_true(not f.read_into(rows[0]))
    assert_equal(rows[0].name(), "a")
    var invalid = FaiReader(MemoryReader("bad\t4\t0\t80\t40"))
    with assert_raises():
        _ = invalid.read_into(rows[0])
    assert_equal(rows[0].name(), "a")
    assert_equal(rows[0].length(), Int64(4))


def test_bed_extras_and_invalid_blocks() raises:
    var prefix = "chr1\t0\t10\tmy name\t1\t+"
    var b = BedReader[6, MemoryReader](MemoryReader(prefix + "\tx\ty\tz\t"))
    var owned = b.next_record()
    assert_equal(len(owned.value().OtherFields.value()), 4)
    assert_equal(len(owned.value().OtherFields.value()[3]), 0)
    var more = prefix + "\t0\t10\t0\t2\t3,4\t0,6" + String("\tx") * 25
    var wide = BedReader[12, MemoryReader](MemoryReader(more), capacity=5)
    assert_equal(len(wide.next_record().value().OtherFields.value()), 25)
    for suffix in [
        "3,4\t0,2",
        "3,2\t0,6",
        "3,4\t0,",
        "3,4\t0,18446744073709551615",
    ]:
        var bad = BedReader[12, MemoryReader](
            MemoryReader(prefix + "\t0\t10\t0\t2\t" + suffix)
        )
        with assert_raises():
            _ = bad.next_record()


def test_header_only_and_row_context() raises:
    var header = DelimitedReader(
        MemoryReader("a\tb"), has_header=True, capacity=3, max_capacity=3
    )
    assert_true(header.header())
    assert_true(not header.next_record())
    assert_true(not header.next_view())
    var bad = BedReader[3, MemoryReader](
        MemoryReader("#c\r\nx\t0\t1\r\nx\t+1\t2"), capacity=4
    )
    assert_true(bad.next_record())
    var view = bad.next_view().value().copy()
    try:
        view.validate()
    except e:
        assert_equal(e.record_number, 2)
        assert_equal(e.line_number, 3)
        assert_equal(e.file_position, Int64(11))
        return
    raise Error("Expected signed BED field to fail")


def test_fasta_boundaries_and_description() raises:
    for size in range(1, 18):
        var data = ">id\tone two three\r\nACDN\r\nM*X\r\n>next\nY"
        var r = FastaReader(MemoryReader(data), capacity=size)
        var row = r.next_view().value().copy()
        assert_equal(row.definition().Id.to_string(), "id")
        assert_equal(
            row.definition().Description.value().to_string(), "one two three"
        )
        assert_equal(String(row.sequence()), "ACDNM*X")
        assert_equal(String(r.next_view().value().sequence()), "Y")
        var bare = FastaReader(MemoryReader(">x\nA\rB"), capacity=size)
        assert_equal(String(bare.next_view().value().sequence()), "A\rB")


def test_profiles_and_checked_lookup() raises:
    var g = Gff3Reader[MemoryReader, strict=True](
        MemoryReader(
            "##gff-version\t3\n##sequence-region x 1"
            " 5\nx\t.\tgene\t1\t2\t.\t+\t.\tID=x"
        )
    )
    var view = g.next_view().value().copy()
    view.validate()
    assert_equal(len(g.sequence_regions()), 1)
    var a = BedReader[3, MemoryReader, strict=True](MemoryReader("a b\t0\t1"))
    with assert_raises():
        _ = a.next_record()
    var i = FaiReader[MemoryReader, strict=True](MemoryReader("x\t0\t0\t0\t0"))
    with assert_raises():
        _ = i.next_record()
    var f = FastaReader[MemoryReader, strict=True](MemoryReader(">x\nAC G\n"))
    with assert_raises():
        _ = f.next_record()
    var gtf = GtfReader(
        MemoryReader('x\t.\tgene\t1\t2\t.\t+\t.\tgene_id "x"; tag "a";tag "b";')
    )
    var attrs = gtf.next_view().value().attributes()
    var n = 0
    for _ in attrs.items():
        n += 1
    assert_equal(n, 3)
    for _ in attrs.get_all("tag"):
        n += 1
    assert_equal(n, 5)


def test_score_syntax() raises:
    for score in ["NaN", "1.2tail", "1e+", "e2", "--2", "1.2.3"]:
        var g = Gff3Reader(
            MemoryReader("x\t.\tgene\t1\t2\t" + score + "\t.\t.\t.")
        )
        var v = g.next_view().value().copy()
        with assert_raises():
            _ = v.score()
    var t = GtfReader(MemoryReader("x\t.\tgene\t1\t2\t-1.5e2\t.\t.\t."))
    assert_equal(t.next_view().value().score().value(), Float64(-150))


def test_independent_attribute_index() raises:
    var prefix = "x\t.\tgene\t1\t2\t.\t+\t.\t"
    var g = Gff3Reader(
        MemoryReader(prefix + "Parent=a%2Cb,c;Parent=d\n" + prefix + "ID=next")
    )
    var index = g.next_view().value().attributes().to_owned()
    assert_true(g.next_record())
    assert_equal(index.get("Parent").value().to_string(), "a,b")
    assert_equal(index.get_all("Parent")[2].to_string(), "d")
    assert_true(not index.get("ID"))
    var t = GtfReader(MemoryReader(prefix + 'tag "a,b"; tag "c";'))
    var tags = t.next_view().value().attributes().to_owned()
    assert_equal(tags.get("tag").value().to_string(), "a,b")
    assert_equal(len(tags.get_all("tag")), 2)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
