"""Exercise the public reader with independently framed, byte-exact BAM data."""

from blazeseq.CONSTS import simd_width
from blazeseq.alignment import BAM
from blazeseq import AlignmentRecord, BamReader, MemoryReader, BgzfReader
from std.testing import TestSuite, assert_equal, assert_raises, assert_true


def put(mut data: List[Byte], n: Int, width: Int = 4):
    for i in range(width):
        data.append(Byte((n >> (8 * i)) & 255))


def member(data: List[Byte]) -> List[Byte]:
    # One stored DEFLATE block. Recompute lengths and CRC even for malformed
    # BAM, so a gzip error cannot accidentally satisfy a parser test.
    var result: List[Byte] = [
        31,
        139,
        8,
        4,
        0,
        0,
        0,
        0,
        0,
        255,
        6,
        0,
        66,
        67,
        2,
        0,
    ]
    put(result, len(data) + 30, 2)
    result.append(1)
    put(result, len(data), 2)
    put(result, 65535 - len(data), 2)
    result.extend(Span(data))
    var crc = 0xFFFFFFFF
    for b in data:
        crc ^= Int(b)
        for _ in range(8):
            crc = (crc >> 1) ^ (0xEDB88320 if crc & 1 else 0)
    put(result, crc ^ 0xFFFFFFFF)
    put(result, len(data))
    return result^


def header(text: String = "", refs: Int = 0) -> List[Byte]:
    var data: List[Byte] = [66, 65, 77, 1]
    put(data, text.byte_length())
    data.extend(text.as_bytes())
    put(data, refs)
    for _ in range(refs):
        put(data, 2)
        data.append(114)  # r
        data.append(0)
        put(data, 100)
    return data^


def body() -> List[Byte]:
    # Unplaced, no mate, missing name, sequence and quality.
    var data = List[Byte](length=32, fill=0)
    for p in [0, 4, 20, 24]:
        for i in range(4):
            data[p + i] = 255
    data[8] = 2
    data[9] = 255
    data[14] = 4
    data.append(42)
    data.append(0)
    return data^


def frame(data: List[Byte]) -> List[Byte]:
    var result = List[Byte]()
    put(result, len(data))
    result.extend(Span(data))
    return result^


def reader(data: List[Byte]) raises -> BamReader[BgzfReader[MemoryReader]]:
    var stream = header()
    stream.extend(frame(data))
    return BamReader(MemoryReader(member(stream)), capacity=1)


def reject(data: List[Byte], reason: String) raises:
    var r = reader(data)
    with assert_raises(contains=reason):
        _ = r.next_decoded()
    # Encoded rows may defer content checks, but no malformed body may pass validate().
    var ordinary = reader(data)
    with assert_raises(contains=reason):
        ordinary.next_view().value().validate()


def bad_header(data: List[Byte], reason: String) raises:
    with assert_raises(contains=reason):
        _ = BamReader(MemoryReader(member(data)), capacity=1)


def test_header_and_dictionary() raises:
    var empty = BamReader(
        MemoryReader(member(header())), capacity=1, max_header_bytes=12
    )
    assert_equal(empty.header().reference_count(), 0)
    assert_true(not empty.next_view())
    assert_true(not empty.next_record())
    var binary = BamReader(MemoryReader(member(header("", 1))), capacity=1)
    assert_equal(binary.header().reference_id("r").value(), 0)
    assert_equal(binary.header().lengths[0], 100)
    assert_true(not binary.header().reference_id("s"))
    var data = header("@HD\tVN:1.6\r\n@SQ\tSN:r\tLN:100\n@CO\ttest", 1)
    var r = BamReader(
        MemoryReader(member(data)), capacity=1, max_header_bytes=len(data)
    )
    assert_equal(r.header().line_count(), 3)
    assert_equal(String(unsafe_from_utf8=r.header().line(0)), "@HD\tVN:1.6")
    assert_true(not r.next_view())
    with assert_raises(contains="reference count"):
        _ = BamReader(
            MemoryReader(member(data)), max_header_bytes=len(data) - 1
        )
    for i in range(len(data)):
        bad_header(List(data[:i]), "Truncated BAM")
    bad_header(header("", 2), "Duplicate reference")
    bad_header(header("@SQ\tSN:r\tLN:100\n"), "reference count")
    bad_header(header("@SQ\tSN:s\tLN:100\n", 1), "Conflicting")
    bad_header(header("bad\n"), "Invalid SAM header")
    var h = header("", 1)
    h[3] = 2
    bad_header(h, "magic")
    h[3] = 1
    h[12] = 1
    bad_header(h, "name length")
    h[12] = 2
    h[17] = 33
    bad_header(h, "Unterminated")
    h[17] = 0
    h[16] = 0
    bad_header(h, "Invalid BAM reference name")
    h[16] = 114
    h[18] = 0
    bad_header(h, "name or length")
    h[21] = 128
    bad_header(h, "name or length")
    for p in [4, 8, 12]:
        var oversized = header("", 1)
        oversized[p + 3] = 128
        bad_header(oversized, "BAM")


def test_capacity_and_record_lengths() raises:
    var data = header()
    data.extend(frame(body()))
    var exact = BamReader(
        MemoryReader(member(data)), capacity=1, max_capacity=34
    )
    assert_true(Bool(exact.next_view()))
    var small = BamReader(
        MemoryReader(member(data)), capacity=1, max_capacity=33
    )
    with assert_raises(contains="exceeds capacity"):
        _ = small.next_record()
    for cap in [0, -1, 35]:
        with assert_raises(contains="Invalid BAM capacity"):
            _ = BamReader(
                MemoryReader(member(data)), capacity=cap, max_capacity=34
            )
    with assert_raises(contains="Invalid BAM capacity"):
        _ = BamReader(MemoryReader(member(data)), capacity=1, max_capacity=31)
    with assert_raises(contains="Invalid BAM capacity"):
        _ = BamReader(MemoryReader(member(data)), max_header_bytes=11)
    for size in [0, 1, 31, 2147483648, 4294967295]:
        var stream = header()
        put(stream, size)
        var r = BamReader(MemoryReader(member(stream)), capacity=3)
        with assert_raises(contains="record size"):
            _ = r.next_view()


def test_record_truncation_and_failure_state() raises:
    var first = header()
    first.extend(frame(body()))
    var second = frame(body())
    for i in range(1, len(second)):
        var data = first.copy()
        data.extend(second[:i])
        var r = BamReader(MemoryReader(member(data)), capacity=3)
        var record = AlignmentRecord[BAM]()
        assert_true(r.read_into(record))
        try:
            _ = r.read_into(record)
        except e:
            assert_equal(e.message, "Truncated BAM input")
            assert_equal(e.record_number, 2)
            assert_equal(e.file_position, Int64(len(first)))
            assert_equal(record.view().flags().bits, UInt16(4))
            with assert_raises(contains="earlier failure"):
                _ = r.next_view()
            continue
        raise Error("Accepted partial BAM record at byte ", i)


def test_short_core_and_cigar_in_both_framers() raises:
    for size in range(32):
        var data = header()
        put(data, size)
        data.extend(List[Byte](length=size, fill=0))
        var scalar = BamReader(decoded=MemoryReader(data.copy()))
        with assert_raises(contains="record size"):
            _ = scalar.next_view()
        var batches = BamReader(decoded=MemoryReader(data^)).batches()
        with assert_raises(contains="record size"):
            _ = batches.next_batch()

    for n in range(4):
        var data = body()
        data[12] = 1
        data.extend(List[Byte](length=n, fill=0))
        reject(data, "record layout")
        var raw = header()
        raw.extend(frame(data))
        var batches = BamReader(decoded=MemoryReader(raw^)).batches()
        with assert_raises(contains="record layout"):
            _ = batches.next_batch()


def test_deferred_array_word_across_members() raises:
    # A complete, unaligned CIGAR followed by an incomplete B:I count
    # or value. A malformed tag must not prevent ordinary CIGAR iteration.
    for n in range(8):
        var data = body()
        data[12] = 1
        put(data, 16)
        data.extend("XYBI".as_bytes())
        var words = List[Byte]()
        put(words, 1)
        put(words, 42)
        data.extend(words[:n])
        var raw = header()
        raw.extend(frame(data))
        var split = len(raw) - n
        var compressed = member(List(Span(raw)[:split]))
        compressed.extend(member(List(Span(raw)[split:])))
        var r = BamReader(MemoryReader(compressed^), workers=4, capacity=1)
        var row = r.next_view().value()
        var length = 0
        for op in row.cigar():
            length += op.length
        assert_equal(length, 1)
        with assert_raises(contains="Truncated BAM"):
            _ = row.tags()
        reject(data, "Truncated BAM")


def test_every_member_split() raises:
    var data = header("", 1)
    data.extend(frame(body()))
    # Place a second record across every possible split, including its
    # CIGAR, packed sequence, quality and auxiliary payload.
    var mapped = body()
    for p in range(8):
        mapped[p] = 0
    mapped[12] = 1
    mapped[14] = 0
    mapped[16] = 2
    mapped[32] = 113
    put(mapped, 2 << 4)
    mapped.extend([0x12, 0, 93, 78, 77, 67, 1])  # AC, !~, NM:C:1
    data.extend(frame(mapped))
    for i in range(1, len(data)):
        var stream = member(List(data[:i]))
        stream.extend(member(List[Byte]()))
        stream.extend(member(List(data[i:])))
        var r = BamReader(MemoryReader(stream^), capacity=3)
        var rec = AlignmentRecord[BAM]()
        assert_true(r.read_into(rec))
        var second = r.next_view().value()
        assert_equal(String(second.reference_name()), "r")
        assert_equal(String(second.sequence()), "AC")
        assert_equal(String(second.quality().checked()), "!~")
        assert_equal(String(second.cigar().checked()), "2M")
        assert_equal(second.raw_tags()[3], Byte(1))
        assert_true(not r.read_into(rec))
        assert_true(not r.next_view())
        var row = rec.view()
        assert_true(row.flags().is_unmapped())
        assert_true(not row.position())
        assert_true(not row.mate_position())
        assert_true(not row.mapping_quality())
        assert_equal(String(row.qname()), "")
        assert_equal(String(row.reference_name()), "")
        assert_equal(String(row.mate_reference_name()), "")
        assert_equal(String(row.cigar().checked()), "")
        assert_equal(row.sequence_length(), 0)
        with assert_raises(contains="Missing quality"):
            _ = row.phred(0)


def test_corrupt_member_after_record() raises:
    var data = header()
    data.extend(frame(body()))
    var stream = member(data)
    var bad = member(frame(body()))
    bad[len(bad) - 8] ^= 1
    stream.extend(bad^)
    var r = BamReader(MemoryReader(stream^))
    var rec = AlignmentRecord[BAM]()
    assert_true(r.read_into(rec))
    with assert_raises(contains="BGZF at compressed byte"):
        _ = r.read_into(rec)
    assert_true(rec.view().flags().is_unmapped())
    with assert_raises(contains="earlier failure"):
        _ = r.next_record()


def test_invalid_core_and_name() raises:
    for p in [0, 20]:
        for id in [-2, 0, 2147483647]:
            var data = body()
            for i in range(4):
                data[p + i] = Byte((id >> (8 * i)) & 255)
            reject(data, "reference ID")
    for p in [4, 16, 24]:
        var data = body()
        data[p + 3] = 128
        reject(data, "position or sequence length")
    for n in [0, 1, 3, 255]:
        var data = body()
        data[8] = Byte(n)
        reject(data, "record layout")
    for p in [12, 13, 16, 18, 33]:
        var data = body()
        data[p] = 1
        reject(data, "record layout")
    for ch in [0, 9, 32, 64, 127, 255]:
        var data = body()
        data[32] = Byte(ch)
        reject(data, "QNAME")


def test_packed_sequence_and_quality() raises:
    var data = body()
    data[16] = 3
    data.append(0x01)
    data.append(0x2F)  # low nibble is padding, deliberately nonzero
    data.append(0)
    data.append(1)
    data.append(93)
    var r = reader(data)
    var row = r.next_view().value()
    assert_equal(String(row.sequence()), "=AC")
    assert_equal(String(row.quality().checked()), '!"~')
    assert_equal(row.phred(2), Byte(93))
    for i in [-1, 3]:
        with assert_raises(contains="base index"):
            _ = row.sequence()[i]
        with assert_raises(contains="quality index"):
            _ = row.phred(i)
    for i in range(36, 39):
        for score in [94, 254, 255]:
            var bad = data.copy()
            bad[i] = Byte(score)
            reject(bad, "quality")
    for i in range(36, 39):
        data[i] = 255
    var missing = reader(data)
    assert_equal(len(missing.next_view().value().quality()), 0)


def test_cigar_validation() raises:
    for code in range(9, 16):
        var data = body()
        data[12] = 1
        put(data, 16 + code)
        reject(data, "opcode")
    var data = body()
    data[12] = 1
    put(data, 2 << 4)
    var absent = reader(data)
    assert_equal(String(absent.next_view().value().cigar().checked()), "2M")
    data[16] = 1
    data.append(0x10)
    data.append(30)
    reject(data, "lengths differ")
    data[12] = 2
    reject(data, "record layout")


def check_tags(tags: List[Byte]) raises:
    var data = body()
    data.extend(Span(tags))
    var r = reader(data)
    var opt = r.next_record()
    var rec = opt.take()
    var raw = rec.view().raw_tags()
    assert_equal(len(raw), len(tags))
    for i in range(len(raw)):
        assert_equal(raw[i], tags[i])
    for i in range(1, len(tags)):
        var truncated = body()
        truncated.extend(tags[:i])
        reject(truncated, "BAM")


def test_auxiliary_types_and_truncations() raises:
    # Each valid field is also cut at every internal byte boundary.
    for kind in String("AcCsSiIfd").as_bytes():
        var size = 1
        if kind == 115 or kind == 83:
            size = 2
        elif kind == 105 or kind == 73 or kind == 102:
            size = 4
        elif kind == 100:
            size = 8  # HTSlib double extension
        var scalar: List[Byte] = [88, 48, kind]
        put(scalar, 65, size)
        check_tags(scalar)
        if kind != 65 and kind != 100:
            for n in [0, 2]:
                var array: List[Byte] = [88, 49, 66, kind]
                put(array, n)
                array.extend(List[Byte](length=n * size, fill=7))
                check_tags(array)
    check_tags([88, 89, 90, 0])
    check_tags([88, 89, 90, 65, 32, 66, 0])
    check_tags([88, 89, 72, 48, 70, 0])
    for kind in [0, 65, 90, 72, 66, 100]:
        var data = body()
        data.extend([88, 89, 66, Byte(kind)])
        put(data, 0)
        reject(data, "tag type")
    var huge = body()
    huge.extend([88, 89, 66, 73])
    put(huge, 4294967295)
    reject(huge, "tag payload")
    var unknown = body()
    unknown.extend([88, 89, 63])
    reject(unknown, "tag type")
    var digit = body()
    digit.extend([48, 89, 90, 0])
    reject(digit, "tag name")
    for bad in [0, 32, 58, 127]:
        for p in [34, 35]:
            var data = body()
            data.extend([88, 89, 90, 0])
            data[p] = Byte(bad)
            reject(data, "tag name")


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()


def test_completion_status() raises:
    for marker in [False, True]:
        var data = header()
        data.extend(frame(body()))
        var stream = member(data)
        if marker:
            stream.extend(member(List[Byte]()))
        var r = BamReader(MemoryReader(stream^), capacity=1)
        assert_true(r.has_more())
        assert_true(not r.missing_eof_marker())
        assert_true(Bool(r.next_view()))
        assert_true(not r.missing_eof_marker())
        assert_true(not r.next_record())
        assert_true(not r.has_more())
        assert_equal(r.missing_eof_marker(), not marker)
        assert_true(not r.next_view())


def test_auxiliary_validation() raises:
    var cases: List[List[Byte]] = [
        [88, 89, 72, 65, 0],
        [88, 89, 72, 65, 71, 0],
        [88, 89, 65, 32],
        [88, 89, 90, 0, 88, 89, 67, 0],
    ]
    for tags in cases:
        var data = body()
        data.extend(Span(tags))
        with assert_raises():
            var r = reader(data)
            _ = r.next_decoded()
        var deferred = reader(data)
        var row = deferred.next_view().value()
        with assert_raises():
            _ = row.tags()


def test_short_cg() raises:
    var data = body()
    data[12] = 2
    data[16] = 2
    put(data, 36)  # 2S
    put(data, 35)  # 2N
    data.extend([0x12, 0, 0, 67, 71, 66, 73])
    put(data, 3)
    put(data, 16)
    put(data, 17)
    put(data, 18)
    var r = reader(data)
    var row = r.next_view().value()
    assert_equal(String(row.cigar().checked()), "1M1I1D")
    assert_equal(len(row.raw_tags()), 20)
    data[len(data) - 4] = 31
    reject(data, "opcode")
    data[48] = 67
    var bad = reader(data)
    var malformed = bad.next_view().value()
    assert_equal(malformed.sequence_length(), 2)
    with assert_raises(contains="CG:B,I"):
        _ = malformed.cigar()
    with assert_raises(contains="CG:B,I"):
        _ = malformed.to_record().tags()
    reject(data, "CG:B,I")


def test_qname_chunk_boundaries() raises:
    for size in [15, 16, 17, 31, 32, 33, 254]:
        var data = body()
        data[8] = Byte(size + 1)
        data[32] = 33
        data[33] = 126
        for _ in range(size - 2):
            data.append(126)
        data.append(0)
        var valid = reader(data)
        assert_equal(valid.next_view().value().qname().byte_length(), size)
        for offset in [0, 14, size // 2, size - 1]:
            for invalid in [32, 64, 127, 255]:
                var bad = data.copy()
                bad[32 + offset] = Byte(invalid)
                reject(bad, "QNAME")


def test_quality_chunk_boundaries() raises:
    for size in [
        simd_width - 1,
        simd_width,
        simd_width + 1,
        2 * simd_width + 3,
    ]:
        var data = body()
        data[16] = Byte(size)
        for _ in range((size + 1) // 2):
            data.append(0x11)
        var start = len(data)
        for _ in range(size):
            data.append(93)
        # A following tag with a 255 byte must not affect validation.
        data.extend([88, 89, 67, 255])
        var valid = reader(data)
        assert_equal(len(valid.next_view().value().quality()), size)
        for i in [0, size // 2, size - 1]:
            var bad = data.copy()
            bad[start + i] = 94
            reject(bad, "quality score")
        for i in range(size):
            data[start + i] = 255
        var missing = reader(data)
        assert_equal(len(missing.next_view().value().quality()), 0)
        for i in [1, size // 2, size - 1]:
            var bad = data.copy()
            bad[start + i] = 93
            reject(bad, "missing BAM quality")


def test_tag_terminator_boundaries() raises:
    for size in [
        0,
        1,
        simd_width - 1,
        simd_width,
        simd_width + 1,
        2 * simd_width,
    ]:
        for kind in [90, 72]:
            var data = body()
            data.extend([88, 89, Byte(kind)])
            for _ in range(size):
                data.append(65)
            reject(data, "Unterminated BAM tag")
            data.append(0)
            data.extend([78, 77, 67, 0])
            if kind == 72 and size % 2:
                reject(data, "Odd-length hex")
                continue
            var valid = reader(data)
            var row = valid.next_view().value()
            assert_equal(len(row.tag("XY").value().raw_value()), size)
            assert_equal(row.tag("NM").value().as_int(), 0)
