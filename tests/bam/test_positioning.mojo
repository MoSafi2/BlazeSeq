"""Byte offsets, virtual offsets and read-ahead across SAM/BAM boundaries."""

from blazeseq import (
    BamReader,
    SamReader,
    BgzfReader,
    FileReader,
    MemoryReader,
    VirtualOffset,
    Tellable,
    Seekable,
)
from std.pathlib import Path
from std.testing import TestSuite, assert_equal, assert_raises, assert_true
from test_boundaries import member, header, frame, body
from test_build_index import _ForwardOnly

comptime ROOT = "tests/test_data/alignment/"


def _restore[
    R: Seekable
](mut reader: R, pos: R.Position) raises where conforms_to(
    R.Position, Equatable
):
    reader.seek(pos)
    assert_true(reader.tell() == pos)


def test_capabilities() raises:
    comptime Forward = BgzfReader[_ForwardOnly]
    comptime assert not conforms_to(_ForwardOnly, Tellable)
    comptime assert conforms_to(Forward, Tellable)
    comptime assert not conforms_to(Forward, Seekable)
    comptime assert conforms_to(BamReader[Forward], Tellable)
    comptime assert conforms_to(SamReader[Forward], Tellable)
    comptime assert not conforms_to(BamReader[Forward], Seekable)
    comptime assert not conforms_to(SamReader[Forward], Seekable)
    comptime assert not conforms_to(BamReader[MemoryReader], Tellable)
    comptime assert not conforms_to(SamReader[MemoryReader], Tellable)
    comptime assert not conforms_to(
        BgzfReader[BgzfReader[MemoryReader]], Seekable
    )
    var memory = MemoryReader("abc")
    _restore(memory, 3)
    _restore(memory, 0)
    with assert_raises(contains="beyond EOF"):
        memory.seek(4)
    var file = FileReader(Path(ROOT + "reads.sam"))
    _restore(file, 1)
    with assert_raises(contains="beyond EOF"):
        file.seek(999999)
    assert_equal(file.tell(), 1)
    _restore(file, 0)


def test_bam_sources() raises:
    var data = header()
    data.extend(frame(body()))
    var raw = BamReader(decoded=MemoryReader(data.copy()), capacity=1)
    assert_true(raw.next_view().value().flags().is_unmapped())
    assert_true(not raw.next_view())
    var source = BgzfReader(MemoryReader(member(data)), workers=2)
    var bam = BamReader(decoded=source^)
    assert_equal(bam.workers(), 2)
    var first = bam.tell()
    assert_equal(first.within(), 12)
    assert_true(bam.next_view())
    _restore(bam, first)
    assert_true(bam.next_view())


def test_sam_path() raises:
    for workers in [1, 3]:
        for cap in [1, 4096]:
            var sam = SamReader.open_bgzf(
                ROOT + "reads.sam.bgz", capacity=cap, workers=workers
            )
            var offsets = List[VirtualOffset]()
            for name in ["pair1", "missing", "placed"]:
                offsets.append(sam.tell())
                assert_equal(String(sam.next_view().value().qname()), name)
            assert_true(not sam.next_view())
            with assert_raises(contains="SAM header"):
                sam.seek(VirtualOffset(0))
            with assert_raises(contains="beyond EOF"):
                sam.seek(VirtualOffset(999999, 0))
            with assert_raises(contains="earlier failure"):
                _ = sam.next_view()
            for i in [2, 0, 1]:
                _restore(sam, offsets[i])
                var names = ["pair1", "missing", "placed"]
                assert_equal(String(sam.next_view().value().qname()), names[i])


def test_sam_lookahead() raises:
    var h = String("@HD\tVN:1.6\r\n")
    var a = String("one\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\r")
    var b = String("\ntwo\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*")
    var data = member(List((h + a).as_bytes()))
    var second = VirtualOffset(len(data), 1)
    data.extend(member(List(b.as_bytes())))
    var sam = SamReader(BgzfReader(MemoryReader(data.copy())))
    var first = sam.tell()
    assert_equal(first.within(), h.byte_length())
    assert_equal(String(sam.next_view().value().qname()), "one")
    assert_true(sam.tell() == second)
    assert_equal(String(sam.next_view().value().qname()), "two")
    assert_true(not sam.next_view())
    _restore(sam, second)
    assert_equal(String(sam.next_view().value().qname()), "two")
    var stream = SamReader(BgzfReader(_ForwardOnly(MemoryReader(data^))))
    assert_true(stream.tell() == first)
    _ = stream.next_view()
    assert_true(stream.tell() == second)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
