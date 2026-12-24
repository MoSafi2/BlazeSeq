from std.testing import TestSuite, assert_equal, assert_true
from blazeseq import (
    BamReader,
    Alignment,
    SamReader,
    MemoryReader,
    DecodedAlignment,
)
from test_field_access import sample
from test_boundaries import reader, body, header, frame


def check[A: Alignment](ref row: A) raises:
    assert_equal(
        String(row),
        "*\t4\t*\t0\t255\t1M1I\t*\t0\t0\tAC\t?@\tNM:i:1\tXA:B:c,-1,2",
    )
    assert_equal(repr(row), String(row))
    assert_equal(repr(row.flags()), "4")
    assert_equal(repr(row.sequence()), "AC")
    assert_equal(repr(row.quality()), "?@")
    assert_equal(repr(row.cigar()), "1M1I")
    assert_equal(repr(row.cigar()[0]), "1M")
    assert_equal(repr(row.cigar()[0].kind), "M")
    assert_equal(repr(row.tags()), "NM:i:1\tXA:B:c,-1,2")
    assert_equal(repr(row.tag("NM").value()), "NM:i:1")


def test_display() raises:
    var data = sample()
    data.extend([78, 77, 67, 1, 88, 65, 66, 99, 2, 0, 0, 0, 255, 2])
    var stream = header()
    stream.extend(frame(data))
    var batches = BamReader(decoded=MemoryReader(stream^)).batches[decoded=True](
        max_records=1
    )
    var pending = batches.next_batch()
    var batch = pending.take()
    var pooled = batch[0]
    check(pooled)
    var r = reader(data)
    var row = r.next_view().value()
    check(row)
    var saved = row.to_record()
    check(saved)
    var decoded = DecodedAlignment(saved)
    check(decoded)
    var s = SamReader(
        MemoryReader(
            "*\t4\t*\t0\t255\t1M1I\t*\t0\t0\tAC\t?@\tNM:i:1\tXA:B:c,-1,2\n"
        )
    )
    var sam = s.next_view().value()
    check(sam)
    var owner = sam.to_record()
    check(owner)
    assert_equal(
        repr(owner.tag("XA").value().as_array[DType.int8]()), "[-1, 2]"
    )


def test_missing_and_invalid() raises:
    var empty = reader(body())
    assert_equal(
        String(empty.next_view().value()), "*\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*"
    )
    var bad = reader(sample(30, 94, 31))
    var row = bad.next_view().value()
    assert_true(String(row).startswith("<invalid alignment:"))
    assert_true(repr(row.quality()).startswith("<invalid quality:"))
    assert_true(repr(row.cigar()).startswith("<invalid CIGAR:"))


def test_mapped_and_header() raises:
    var header = "@SQ\tSN:r\tLN:100"
    var line = "read\t1\tr\t2\t60\t1M\t=\t9\t-8\tA\t!\tRG:Z:x\tXX:A:y\tHX:H:AF\tZF:f:1.5"
    var s = SamReader(MemoryReader(header + "\n" + line + "\n"))
    assert_equal(repr(s.header()), header)
    assert_equal(String(s.header().reference(0).value()), header)
    for record in s.header().records():
        assert_equal(repr(record), header)
        for field in record:
            assert_equal(
                repr(field), String(t"{field.name()}:{field.value()}")
            )
    var row = s.next_view().value()
    assert_equal(String(row), line)
    var decoded = DecodedAlignment(row)
    assert_equal(repr(decoded), line)


def test_mate_name_display() raises:
    for mate, expected in [("*", "*"), ("r", "="), ("other", "other")]:
        var prefix = "read\t1\tr\t2\t60\t1M\t"
        var suffix = "\t0\t0\tA\t!"
        var sam = SamReader(MemoryReader(String(t"{prefix}{mate}{suffix}")))
        var row = sam.next_view().value()
        var line = String(t"{prefix}{expected}{suffix}")
        assert_equal(String(row), line)
        assert_equal(String(row.to_record()), line)
        assert_equal(String(DecodedAlignment(row)), line)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
