"""Integrated BAI and CSI output for BGZF SAM."""

from std.os import remove
from std.pathlib import Path
from std.testing import TestSuite, assert_equal, assert_true, assert_raises
from blazeseq import (
    SamReader,
    SamWriter,
    IndexFormat,
    Index,
    Region,
    open_writer,
    BytesIO,
)
from blazeseq.io.readers import _FileReader

comptime SOURCE = "tests/test_data/alignment/indexed.sam"


def test_sidecars() raises:
    for fmt in [IndexFormat.bai, IndexFormat.csi]:
        var path = String("tests/test_data/streamed.sam.bgz")
        var suffix = String(".csi" if fmt == IndexFormat.csi else ".bai")
        var batches = SamReader(SOURCE, capacity=1).batches(max_records=2)
        with SamWriter(
            Path(path),
            batches.header(),
            workers=3,
            index=True,
            index_format=fmt,
        ) as writer:
            while case .some(var batch) = batches.next_batch():
                writer.write_raw(batch)
                writer.flush()
        var idx = Index(path + suffix)
        var rebuilt = Index.build(path, format=fmt)
        rebuilt.write(path + ".expected")
        var a = _FileReader(path + suffix)
        var b = _FileReader(path + ".expected")
        assert_true(a.read_bytes() == b.read_bytes())
        var src = SamReader.open_bgzf(path, workers=2, capacity=1)
        assert_equal(src.workers(), 2)
        _ = src.backend()
        var hits = src.query(idx, Region("chr1", 0, 5))
        assert_equal(String(hits.next_view().value().qname()), "one")
        assert_equal(String(hits.next_view().value().qname()), "two")
        assert_true(not hits.next_view())
        var tail = src.query_unmapped(idx)
        assert_equal(String(tail.next_view().value().qname()), "tail")
        assert_true(not tail.next_view())
        var reader = SamReader.open_bgzf(path)
        while reader.next_view():
            pass
        assert_true(not reader.missing_eof_marker())
        remove(path + suffix)
        remove(path + ".expected")
        remove(path)


def test_logical_long_and_order() raises:
    var path = String("tests/test_data/crossing.sam.gz")
    var hd = String("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:r\tLN:1000\n")
    var line = String("\t0\tr\t2\t60\t1M\t*\t0\t0\tA\tI\tZZ:Z:")
    var text = (
        hd
        + "long"
        + line
        + "x" * 140000
        + "\nbad\t0\tr\t1\t60\t1M\t*\t0\t0\tA\tI\nlast"
        + line
        + "ok\n"
    )
    var reader = SamReader(BytesIO(text^))
    with open_writer(path, reader.header(), index=True) as writer:
        var first = reader.next_decoded()
        writer.write(first.value())
        with assert_raises(contains="order"):
            writer.write_raw(reader.next_view().value())
        writer.write_raw(reader.next_view().value())
    var index = Index(path + ".bai")
    var src = SamReader.open_bgzf(path, capacity=1)
    var hits = src.query(index, Region("r", 1, 2))
    assert_equal(String(hits.next_view().value().qname()), "long")
    assert_equal(String(hits.next_view().value().qname()), "last")
    assert_true(not hits.next_view())
    remove(path + ".bai")
    remove(path)


def test_plain_rejected() raises:
    var reader = SamReader(SOURCE)
    with assert_raises(contains="BGZF"):
        _ = SamWriter("unused.sam", reader.header(), index=True)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
