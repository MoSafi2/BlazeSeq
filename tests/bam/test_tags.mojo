"""Typed auxiliary fields across SAM text, binary BAM and retained records."""

from blazeseq import AlignmentRecord
from blazeseq import (
    DecodedAlignment,
    AlignmentTags,
    BamReader,
    MemoryReader,
    SamReader,
)
from test_boundaries import body, put, reader
from std.testing import TestSuite, assert_equal, assert_raises, assert_true

comptime ROOT = "tests/test_data/alignment/"


def check_pair[
    d: DType
](tags: AlignmentTags, name: StringSpan, lo: Int, hi: Int) raises:
    var t = tags.get(name).value()
    var values = t.as_array[d]()
    assert_equal(len(values), 2)
    assert_equal(Int(values[1]), hi)
    assert_equal(Int(values[0]), lo)
    var n = 0
    for v in values:
        assert_equal(Int(v), lo if n == 0 else hi)
        n += 1
    assert_equal(n, 2)
    # Advancing a copy leaves the original iterable and indexable.
    var cursor = values.__iter__()
    assert_equal(Int(cursor.__next__()), lo)
    assert_equal(len(cursor), 1)
    assert_equal(Int(cursor[0]), hi)
    assert_equal(len(values), 2)
    assert_equal(Int(values[0]), lo)


def check_all(tags: AlignmentTags) raises:
    check_pair[DType.int8](tags, "Xc", -128, 127)
    check_pair[DType.uint8](tags, "XC", 0, 255)
    check_pair[DType.int16](tags, "Xs", -32768, 32767)
    check_pair[DType.uint16](tags, "XS", 0, 65535)
    check_pair[DType.int32](tags, "Xi", -2147483648, 2147483647)
    check_pair[DType.uint32](tags, "XI", 0, 4294967295)
    var floats = tags.get("Xf").value().as_array[DType.float32]()
    assert_equal(floats[1], Float32(2.5))
    var total = Float32(0)
    for v in floats:
        total += v
    assert_equal(total, Float32(1.25))
    var empty = tags.get("XE").value().as_array[DType.uint8]()
    assert_equal(len(empty), 0)
    for _ in empty:
        raise Error("Unexpected element")
    with assert_raises(contains="index"):
        _ = empty[0]
    with assert_raises(contains="index"):
        _ = floats[-1]
    with assert_raises(contains="index"):
        _ = floats[2]
    assert_equal(tags.get("FA").value().as_float(), Float64(-1.25))
    assert_equal(tags.get("AC").value().as_char(), Byte(33))
    assert_equal(String(tags.get("HX").value().as_hex()), "A0BC")
    assert_equal(tags.get("UI").value().as_int(), 4294967295)


def check_decoded_pair[
    d: DType
](row: DecodedAlignment, name: StringSpan, lo: Int, hi: Int) raises:
    var values = row.tag(name).value().as_array[d]()
    assert_equal(len(values), 2)
    assert_equal(Int(values[0]), lo)
    assert_equal(Int(values[1]), hi)


def check_decoded(row: DecodedAlignment) raises:
    check_decoded_pair[DType.int8](row, "Xc", -128, 127)
    check_decoded_pair[DType.uint8](row, "XC", 0, 255)
    check_decoded_pair[DType.int16](row, "Xs", -32768, 32767)
    check_decoded_pair[DType.uint16](row, "XS", 0, 65535)
    check_decoded_pair[DType.int32](row, "Xi", -2147483648, 2147483647)
    check_decoded_pair[DType.uint32](row, "XI", 0, 4294967295)
    var floats = row.tag("Xf").value().as_array[DType.float32]()
    assert_equal(floats[0], Float32(-1.25))
    assert_equal(floats[1], Float32(2.5))
    assert_equal(len(row.tag("XE").value().as_array[DType.uint8]()), 0)
    assert_equal(row.tag("FA").value().as_float(), Float64(-1.25))
    assert_equal(row.tag("AC").value().as_char(), Byte(33))
    assert_equal(String(row.tag("HX").value().as_hex()), "A0BC")
    assert_equal(row.tag("UI").value().as_int(), 4294967295)


def test_sam_tags() raises:
    var r = SamReader(
        MemoryReader(
            "r\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\tXc:B:c,-128,+127\tXC:B:C,0,255"
            "\tXs:B:s,-32768,32767\tXS:B:S,0,65535\tXi:B:i,-2147483648,2147483647"
            "\tXI:B:I,0,4294967295\tXf:B:f,-1.25,25e-1\tXE:B:C\tFA:f:-1.25"
            "\tAC:A:!\tHX:H:A0BC\tUI:i:+4294967295\n"
        )
    )
    var row = r.next_view().value()
    check_all(row.tags())
    var decoded = DecodedAlignment()
    decoded.replace(row)
    check_decoded(decoded)


def test_bam_tags() raises:
    var data = body()
    for code in [99, 67, 115, 83, 105, 73]:
        var width = 1 if code in [99, 67] else (2 if code in [115, 83] else 4)
        var limit = 1 << (width * 8)
        var lo = -(limit // 2) if code >= 97 else 0
        var hi = lo + limit - 1
        data.extend([88, Byte(code), 66, Byte(code)])
        put(data, 2)
        put(data, lo, width)
        put(data, hi, width)
        data.extend([85, Byte(code), Byte(code)])
        put(data, lo if code >= 97 else hi, width)
    data.extend("XfBf".as_bytes())
    put(data, 2)
    put(data, 0xBFA00000)
    put(data, 0x40200000)
    data.extend("XEBC".as_bytes())
    put(data, 0)
    data.extend("FAf".as_bytes())
    put(data, 0xBFA00000)
    data.extend("ACA!HXHA0BC".as_bytes())
    data.append(0)
    data.extend("FDd".as_bytes())
    put(data, 0x3FF0000000000001, 8)
    var r = reader(data)
    var row = r.next_view().value()
    check_all(row.tags())
    var decoded = DecodedAlignment()
    decoded.replace(row)
    check_decoded(decoded)
    for name in ["Uc", "UC", "Us", "US", "Ui", "UI"]:
        assert_equal(
            decoded.tag(name).value().as_int(), row.tag(name).value().as_int()
        )
        assert_equal(
            String(decoded.tag(name).value().kind()),
            String(row.tag(name).value().kind()),
        )
    assert_equal(
        decoded.tag("FD").value().as_float(), Float64(1.0000000000000002)
    )
    assert_equal(row.tag("Uc").value().as_int(), -128)
    assert_equal(row.tag("UC").value().as_int(), 255)
    assert_equal(row.tag("Us").value().as_int(), -32768)
    assert_equal(row.tag("US").value().as_int(), 65535)
    assert_equal(row.tag("Ui").value().as_int(), -2147483648)
    assert_equal(row.tag("FD").value().as_float(), Float64(1.0000000000000002))


def test_lookup_and_storage() raises:
    var bam = BamReader(ROOT + "reads.bam")
    var sam = SamReader(ROOT + "reads.sam")
    var binary = bam.next_record()
    var text = sam.next_record()
    _ = bam.next_view()
    _ = sam.next_view()
    _check_retained(binary.value())
    _check_retained(text.value())


def _check_retained[e: Int](ref record: AlignmentRecord[e]) raises:
    var binary = record.is_bam()
    var row = record.view()
    var names = String()
    for field in row.tags():
        names += String(field.name())
    assert_equal(names, "NMZZXY")
    assert_true(not row.tag("nm"))
    assert_equal(row.tag("NM").value().as_int(), 1)
    assert_equal(String(row.tag("ZZ").value().as_string()), "a b")
    var tag = row.tag("XY").value()
    assert_equal(String(tag.kind()), "B")
    assert_equal(String(tag.subtype()), "s")
    var a = tag.as_array[DType.int16]()
    assert_equal(
        Int(a.raw_bytes().unsafe_ptr()),
        Int(tag.raw_value().unsafe_ptr()) + (5 if binary else 2),
    )
    assert_equal(
        Int(a.raw_bytes().unsafe_ptr()) + len(a.raw_bytes()),
        Int(row.raw_tags().unsafe_ptr()) + len(row.raw_tags()),
    )
    assert_equal(a[0], Int16(-2))
    with assert_raises(contains="dtype"):
        _ = tag.as_array[DType.uint16]()
    with assert_raises(contains="integer"):
        _ = tag.as_int()
    with assert_raises(contains="array"):
        _ = row.tag("NM").value().as_array[DType.int8]()
    for bad in ["", "N", "XYZ", "0A", "A:"]:
        with assert_raises(contains="name"):
            _ = row.tag(bad)


def test_empty_and_mismatched_tags() raises:
    var r = SamReader(
        MemoryReader(
            "r\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\tZZ:Z:\tHX:H:\tNN:i:-2147483648\r\n"
            "s\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\n"
        ),
        capacity=1,
    )
    var row = r.next_view().value()
    assert_equal(String(row.tag("ZZ").value().as_string()), "")
    assert_equal(String(row.tag("HX").value().as_hex()), "")
    var n = row.tag("NN").value()
    assert_equal(n.as_int(), -2147483648)
    with assert_raises(contains="floating"):
        _ = n.as_float()
    with assert_raises(contains="character"):
        _ = n.as_char()
    with assert_raises(contains="string"):
        _ = n.as_string()
    with assert_raises(contains="hex"):
        _ = n.as_hex()
    with assert_raises(contains="array"):
        _ = n.subtype()
    var empty = r.next_view().value()
    assert_true(not empty.tag("ZZ"))
    for _ in empty.tags():
        raise Error("Unexpected field")


def test_long_array() raises:
    var r = BamReader(ROOT + "long.bam", capacity=1)
    var a = r.next_view().value().tag("CG").value().as_array[DType.uint32]()
    assert_equal(len(a), 65536)
    assert_equal(a[0], UInt32(16))
    assert_equal(a[65535], UInt32(17))


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
