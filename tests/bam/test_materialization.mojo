"""Check packed and text bulk paths against scalar field access."""

from std.testing import TestSuite, assert_equal, assert_raises, assert_true
from std.memory import bitcast
from blazeseq import (
    Alignment,
    AlignmentRecord,
    BamReader,
    DecodedAlignment,
    MemoryReader,
    SamReader,
)
from blazeseq.CONSTS import simd_width
from test_boundaries import body, frame, header, member, put, reader


def _check[A: Alignment](ref row: A, mut dst: List[Byte]) raises:
    var bases = row.sequence()
    bases.decode_into(dst)
    assert_equal(len(dst), len(bases))
    for i in range(len(bases)):
        assert_equal(dst[i], bases[i])
    var scores = row.quality()
    scores.decode_into(dst)
    assert_equal(len(dst), len(scores))
    for i in range(len(scores)):
        assert_equal(dst[i], scores[i])


def test_all_packed_pairs_and_odd_padding() raises:
    var dst = List[Byte](length=600, fill=255)
    var decoded = DecodedAlignment()
    for n in [512, 511, 1, 0, 3]:
        var data = body()
        data[16] = Byte(n & 255)
        data[17] = Byte(n >> 8)
        for i in range((n + 1) // 2):
            data.append(Byte(i))
        for i in range(n):
            data.append(Byte(i % 94))
        var source = reader(data)
        var row = source.next_view().value()
        _check(row, dst)
        var record = row.to_record()
        _check(record, dst)
        decoded.replace(record)
        assert_equal(String(decoded.sequence()), String(row.sequence()))
        assert_equal(String(decoded.quality()), String(row.quality().checked()))
        _check(decoded, dst)


def test_sam_vector_edges() raises:
    var dst = List[Byte]()
    var decoded = DecodedAlignment()
    for n in range(1, 2 * simd_width + 3):
        var text = String("q\t4\t*\t0\t0\t*\t*\t0\t0\t")
        var seq = text.byte_length()
        for i in range(n):
            text.write(chr(Int("aZ=.".as_bytes()[i % 4])))
        text.write("\t")
        for i in range(n):
            text.write(chr(33 + (i * 13) % 94))
        text.write("\tZZ:Z:a b\tNM:i:2\r\n")
        var sam = SamReader(MemoryReader(text.as_bytes()), capacity=3)
        var row = sam.next_view().value()
        _check(row, dst)
        var record = row.to_record()
        _check(record, dst)
        decoded.replace(record)
        assert_equal(String(decoded.tag("ZZ").value().as_string()), "a b")
        assert_equal(String(decoded.quality()), String(row.quality().checked()))
        for i in [seq, seq + n - 1, seq + n + 1, seq + 2 * n]:
            var bad = List(text.as_bytes())
            bad[i] = 63 if i < seq + n else 127
            var invalid = SamReader(MemoryReader(bad^))
            with assert_raises():
                _ = invalid.read_into(decoded)
            assert_equal(
                String(decoded.quality()), String(row.quality().checked())
            )


def test_retained_reference_slices() raises:
    var decoded = DecodedAlignment()
    var sam = SamReader(MemoryReader("r\t0\tleft\t1\t1\t*\tright\t1\t0\t*\t*"))
    assert_true(sam.read_into(decoded))
    # Headerless names have the same missing dictionary ID but distinct bytes.
    assert_equal(String(decoded.reference_name()), "left")
    assert_equal(String(decoded.mate_reference_name()), "right")
    var data = body()
    for p in [0, 20]:
        for i in range(4):
            data[p + i] = 0
    var raw = header("", 1)
    raw.extend(frame(data))
    var bam = BamReader(MemoryReader(member(raw)), capacity=1)
    var item = bam.next_record()
    var record = item.take()
    assert_equal(len(record._data), len(data) + 1)
    var retained = AlignmentRecord(record)
    assert_equal(String(retained.reference_name()), "r")
    assert_equal(String(retained.mate_reference_name()), "r")
    decoded.replace(retained)
    assert_equal(len(decoded._names), 1)
    assert_equal(String(decoded.mate_reference_name()), "r")


def test_unaligned_arrays_and_scalar_bits() raises:
    var data = body()
    data.extend("XYC".as_bytes())
    data.append(7)
    for name in ["Xa", "Xb"]:
        data.extend(name.as_bytes())
        data.extend("BI".as_bytes())
        put(data, 257)
        for i in range(257):
            put(data, 4294967295 - i)
    data.extend("FDd".as_bytes())
    put(data, 0, 4)
    put(data, 0x80000000, 4)
    var source = reader(data)
    var row = source.next_view().value()
    var decoded = DecodedAlignment(row)
    var dst = List[UInt32](length=300, fill=0)
    for name in ["Xa", "Xb"]:
        var tag = row.tag(name).value()
        tag.decode_array_into(dst)
        var stored = decoded.tag(name).value().as_array[DType.uint32]()
        assert_equal(len(dst), 257)
        for i in range(257):
            assert_equal(dst[i], UInt32(4294967295 - i))
            assert_equal(stored[i], dst[i])
        with assert_raises():
            row.tag("XY").value().decode_array_into(dst)
        assert_equal(len(dst), 257)
    var neg_zero = decoded.tag("FD").value().as_float()
    assert_equal(bitcast[DType.uint64](neg_zero), UInt64(1) << 63)
    assert_equal(len(decoded._tags.text), 0)


def test_nonfinite_float_array_bits() raises:
    # HiFi BAM can carry non-finite B:f values that have no SAM spelling.
    var data = body()
    var bits = [0xFF800000, 0x7F800000, 0x7FC01234, 0x80000000]
    data.extend("zsBf".as_bytes())
    put(data, len(bits))
    for value in bits:
        put(data, value)
    var source = reader(data)
    var row = source.next_view().value()
    var packed = row.tag("zs").value().as_array[DType.float32]()
    var decoded = DecodedAlignment(row)
    var stored = decoded.tag("zs").value().as_array[DType.float32]()
    for i in range(len(bits)):
        assert_equal(bitcast[DType.uint32](packed[i]), UInt32(bits[i]))
        assert_equal(bitcast[DType.uint32](stored[i]), UInt32(bits[i]))


def test_distinct_tag_keys_and_late_duplicate() raises:
    var data = body()
    var keys = StringSpan(
        "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789"
    )
    for a in keys.as_bytes()[:52]:
        for b in keys.as_bytes():
            data.extend([a, b, 67, 1])
    var source = reader(data)
    var decoded = DecodedAlignment()
    assert_true(source.read_into(decoded))
    assert_equal(len(decoded.tags()), 52 * 62)
    assert_equal(decoded.tag("z9").value().as_int(), 1)
    data.extend("AAC!".as_bytes())
    var bad = reader(data)
    with assert_raises(contains="Duplicate"):
        _ = bad.read_into(decoded)
    assert_equal(len(decoded.tags()), 52 * 62)
    assert_equal(decoded.tag("AA").value().as_int(), 1)


def test_exact_limit_over_many_members() raises:
    var data = body()
    data.extend("ZZZ".as_bytes())
    data.extend(List[Byte](length=135000, fill=97))
    data.append(0)
    var raw = header()
    raw.extend(frame(data))
    var end = len(raw)
    raw.extend(frame(body()))
    var stream = List[Byte]()
    # Split the prefix, both ends of a long tag and the next record.
    var start = 0
    var last_block = 0
    for stop in [13, 15, 51, 64000, 128000, end - 1, len(raw)]:
        last_block = len(stream)
        stream.extend(member(List(raw[start:stop])))
        start = stop
    var small = BamReader(
        MemoryReader(stream.copy()), capacity=3, max_capacity=len(data) - 1
    )
    with assert_raises(contains="exceeds capacity"):
        _ = small.next_view()
    var bam = BamReader(
        MemoryReader(stream^), capacity=3, max_capacity=len(data)
    )
    var first = bam.tell()
    var owner = DecodedAlignment()
    assert_true(bam.read_into(owner))
    assert_equal(len(owner.tag("ZZ").value().as_string().as_bytes()), 135000)
    var second = bam.tell()
    assert_equal(second.compressed(), last_block)
    assert_equal(second.within(), 1)
    assert_true(bam.read_into(owner))
    assert_equal(len(owner.tags()), 0)
    assert_true(not bam.read_into(owner))
    bam.seek(first)
    assert_equal(len(bam.next_view().value().raw_tags()), 135004)
    assert_true(bam.tell() == second)


def test_signed_coordinate_limits_and_cigar() raises:
    var sam = SamReader(
        MemoryReader(
            "q\t0\tr\t2147483647\t254\t2147483647D1M\t=\t2147483647\t-2147483648\tA\t!\n"
            "q\t0\tr\t2147483647\t254\t2147483648D\t=\t2147483647\t0\t*\t*\n"
        )
    )
    var decoded = DecodedAlignment()
    assert_true(sam.read_into(decoded))
    assert_equal(decoded.position().value(), 2147483646)
    assert_equal(decoded.mate_position().value(), 2147483646)
    assert_equal(decoded.template_length(), -2147483648)
    assert_equal(decoded.reference_span(), 2147483648)
    assert_equal(decoded.alignment_end().value(), 4294967294)
    with assert_raises(contains="outside SAM range"):
        _ = sam.read_into(decoded)
    assert_equal(decoded.reference_span(), 2147483648)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
