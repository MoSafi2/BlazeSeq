"""Regression cases for plain loops, typed cursors and indexed reads."""
from std.sys import size_of
from std.testing import TestSuite, assert_equal, assert_true, assert_raises
from blazeseq import (
    Alignment,
    BamRecord,
    BamView,
    SamRecord,
    SamView,
    DecodedAlignment,
    BamReader,
    SamReader,
    MemoryReader,
    CigarKind,
    CigarOp,
)
from blazeseq.alignment import AlignmentFieldErrorKind, CigarOperations
from blazeseq.bam.decode import _BamBounds
from test_boundaries import body, put, reader

comptime ROOT = "tests/test_data/alignment/"


def sample(a: Int = 30, b: Int = 31, second: Int = 17) -> List[Byte]:
    var data = body()
    data[12] = 2
    data[16] = 2
    put(data, 16)
    put(data, second)
    data.extend([0x12, Byte(a), Byte(b)])
    return data^


def query[F: CigarOperations](ops: F) raises -> Int:
    var n = 0
    for op in ops:
        if op.kind.consumes_query():
            n += op.length
    return n


def check_traversal[A: Alignment](ref row: A) raises:
    var scores = row.quality()
    var ops = row.cigar()
    var sum = 0
    for q in scores:
        sum += Int(q)
    for op in ops:
        sum += op.length
    assert_equal(sum, 63)
    assert_equal(scores[1], Byte(31))
    assert_equal(ops[1].kind, CigarKind.INSERTION)
    var sc = scores.cursor()
    var oc = ops.cursor()
    var streamed = 0
    while case .some(q) = sc.next_score():
        streamed += Int(q)
    while case .some(op) = oc.next_op():
        streamed += op.length
    assert_equal(streamed, sum)
    assert_equal(query(ops), 2)
    assert_equal(String(ops.checked()), "1M1I")
    assert_equal(String(scores.checked()), "?@")


def test_generic_traversal() raises:
    var r = reader(sample())
    var row = r.next_view().value()
    var saved: BamRecord = row.to_record()
    check_traversal(row)
    check_traversal(saved)
    check_traversal(saved.view())
    var decoded = DecodedAlignment(saved)
    check_traversal(decoded)
    var text = SamReader(MemoryReader("q\t4\t*\t0\t0\t1M1I\t*\t0\t0\tAC\t?@\n"))
    var sam: SamView[_] = text.next_view().value()
    var owner: SamRecord = sam.to_record()
    check_traversal(sam)
    check_traversal(owner)
    check_traversal(owner.view())
    with assert_raises(contains="CIGAR index"):
        _ = sam.cigar()[2]


def test_format_specific_record_reuse() raises:
    var sam = SamReader(ROOT + "reads.sam")
    var bam = BamReader(ROOT + "reads.bam")
    var text = SamRecord()
    var binary = BamRecord()
    for name in ["pair1", "missing", "placed"]:
        assert_true(sam.read_into(text))
        assert_true(bam.read_into(binary))
        assert_equal(String(text.qname()), name)
        assert_equal(String(binary.qname()), name)
        assert_equal(
            String(text.reference_name()), String(binary.reference_name())
        )
        assert_equal(
            String(text.mate_reference_name()),
            String(binary.mate_reference_name()),
        )
        assert_equal(String(text.sequence()), String(binary.sequence()))
    assert_true(not sam.read_into(text))
    assert_true(not bam.read_into(binary))
    assert_equal(String(text.qname()), "placed")
    assert_equal(String(binary.qname()), "placed")


def test_bam_view_round_trip() raises:
    var bam = BamReader(ROOT + "reads.bam")
    var record = bam.next_view().value().to_record()
    var saved = record.view().to_record()
    assert_true(bam.read_into(record))
    assert_equal(String(record.reference_name()), "")
    assert_equal(String(saved.reference_name()), "chr1")
    assert_equal(String(saved.mate_reference_name()), "chr2")
    assert_equal(String(saved.view().mate_reference_name()), "chr2")
    assert_equal(String(saved.tag("ZZ").value().as_string()), "a b")
    saved.validate()


def test_bam_inline_storage() raises:
    # Sizes of the descriptors alone. The payload is borrowed or on the heap.
    comptime View = BamView[ImmStaticOrigin]
    assert_equal(size_of[_BamBounds](), 16)
    comptime if size_of[Int]() == 8:
        assert_equal(size_of[View](), 80)
        assert_equal(size_of[BamRecord](), 56)
        assert_equal(size_of[View.Quality[ImmStaticOrigin].Checked](), 16)
        assert_equal(size_of[View.Cigar[ImmStaticOrigin].Checked](), 40)
        assert_equal(size_of[View.Cigar[ImmStaticOrigin].Iter](), 24)


def test_bounds_before_narrowing() raises:
    # The largest positive l_seq has a QUAL end beyond signed Int32.
    # Reject the truncated body during framing, before publishing a view.
    var data = body()
    data[12] = 255
    data[13] = 255
    for i in range(16, 19):
        data[i] = 255
    data[19] = 127
    var source = reader(data)
    with assert_raises(contains="layout"):
        _ = source.next_view()


def test_checked_field_encodings() raises:
    var bam = reader(sample(0, 93))
    var binary = bam.next_record()
    var sam = SamReader(MemoryReader("q\t4\t*\t0\t0\t1M1I\t*\t0\t0\tAC\t!~\n"))
    var text = sam.next_record()
    var decoded = DecodedAlignment(text.value())
    var numeric = binary.value().quality().checked()
    var ascii_scores = text.value().quality().checked()
    var packed = binary.value().cigar().checked()
    var ascii_ops = text.value().cigar().checked()
    assert_equal(String(numeric), "!~")
    assert_equal(String(ascii_scores), "!~")
    assert_equal(String(packed), "1M1I")
    assert_equal(String(ascii_ops), "1M1I")
    var sc = numeric.cursor()
    var oc = packed.cursor()
    for i in range(2):
        var q = ascii_scores[i]
        assert_equal(q, Byte(i * 93))
        assert_equal(sc.next_score().value(), q)
        assert_equal(decoded.phred(i), q)
        assert_equal(oc.next_op().value().kind, ascii_ops[i].kind)
        assert_equal(decoded.cigar()[i].kind, packed[i].kind)
    assert_true(not sc.next_score())
    assert_true(not oc.next_op())


def test_empty_owner() raises:
    var record = BamRecord()
    record.validate()
    assert_true(record.flags().is_unmapped())
    assert_equal(len(record.quality()), 0)
    assert_equal(len(record.cigar()), 0)
    assert_equal(String(record.qname()), "")
    assert_equal(String(record.reference_name()), "")
    assert_equal(len(record.raw_tags()), 0)
    var copy: BamRecord = record.view().to_record()
    copy.validate()


def test_values() raises:
    var bam = reader(sample(0, 93))
    var row = bam.next_view().value()
    var scores = row.quality()
    var ops = row.cigar()
    var n = 0
    for q in scores:
        var value: Byte = q
        assert_equal(value, scores[n])
        n += 1
    assert_equal(n, 2)
    n = 0
    for op in ops:
        var value: CigarOp = op
        assert_equal(value.kind, ops[n].kind)
        n += 1
    assert_equal(n, 2)
    var validated = ops.checked()
    for _ in range(2):
        var count = 0
        for op in validated:
            count += op.length
        assert_equal(count, 2)
    var sc = scores.cursor()
    var oc = ops.cursor()
    var s = 0
    while case .some(q) = sc.next_score():
        s += Int(q)
    assert_equal(s, 93)
    assert_true(not sc.next_score())
    var text = String()
    while case .some(op) = oc.next_op():
        text.write(op)
    assert_equal(text, "1M1I")
    assert_true(not oc.next_op())


def test_combinators() raises:
    var bam = reader(sample())
    var row = bam.next_view().value()
    var n = 0
    for i, op in enumerate(row.cigar().values()):
        assert_equal(i, n)
        assert_equal(op.length, 1)
        n += 1
    assert_equal(n, 2)
    var total = 0
    for q, op in zip(row.quality().values(), row.cigar().values()):
        total += Int(q) * op.length
    assert_equal(total, 61)
    var broken = reader(sample(30, 94))
    var bad = broken.next_view().value()
    var count = 0
    with assert_raises(contains="quality"):
        for _, _ in zip(bad.quality().values(), bad.cigar().values()):
            count += 1
    assert_equal(count, 0)


def test_index_checks() raises:
    var bam = reader(sample(30, 94, 31))
    var row = bam.next_view().value()
    var q = row.quality()
    var ops = row.cigar()
    assert_equal(q[0], Byte(30))
    assert_equal(ops[0].kind, CigarKind.MATCH)
    for i in [-1, 2, Int.max]:
        with assert_raises(contains="index"):
            _ = q[i]
        with assert_raises(contains="index"):
            _ = ops[i]
    with assert_raises(contains="quality score"):
        _ = q[1]
    with assert_raises(contains="opcode"):
        _ = ops[1]


def test_empty() raises:
    var r = reader(body())
    var row = r.next_view().value()
    var count = 0
    for _ in row.quality():
        count += 1
    for _ in row.cigar():
        count += 1
    assert_equal(count, 0)
    var sc = row.quality().cursor()
    var oc = row.cigar().cursor()
    assert_true(not sc.next_score())
    assert_true(not oc.next_op())


def test_missing() raises:
    var r = reader(sample(255, 255))
    var row = r.next_view().value()
    var n = 0
    for _ in row.quality():
        n += 1
    assert_equal(n, 0)
    var sc = row.quality().cursor()
    assert_true(not sc.next_score())
    assert_true(not sc.next_score())
    with assert_raises(contains="Missing quality"):
        _ = row.quality()[1]


def check_scores(
    a: Int, b: Int, before: Int, at: Int, reason: AlignmentFieldErrorKind
) raises:
    var r = reader(sample(a, b))
    var row = r.next_view().value()
    var count = 0
    with assert_raises(contains="quality"):
        for _ in row.quality():
            count += 1
            break
    assert_equal(count, 0)
    var cursor = row.quality().cursor()
    for _ in range(2):
        var caught = False
        try:
            while case .some(_) = cursor.next_score():
                count += 1
        except err:
            caught = True
            assert_true(err.kind == reason)
            assert_equal(err.index, at)
        assert_true(caught)
        assert_equal(count, before)


def test_malformed_scores() raises:
    check_scores(30, 94, 1, 1, .invalid_score)
    check_scores(254, 31, 0, 0, .invalid_score)
    check_scores(30, 255, 1, 1, .mixed_missing)
    check_scores(255, 31, 0, 1, .mixed_missing)


def test_early_exit() raises:
    var r = reader(sample(30, 94))
    var row = r.next_view().value()
    var sc = row.quality().cursor()
    var n = 0
    while case .some(q) = sc.next_score():
        n += Int(q)
        break
    assert_equal(n, 30)
    with assert_raises(contains="quality score"):
        _ = sc.next_score()
    var valid = reader(sample())
    var good = valid.next_view().value()
    with assert_raises(contains="consumer"):
        for q in good.quality():
            if q == 30:
                raise Error("consumer failed")


def test_bad_opcode() raises:
    for code in range(9, 16):
        var r = reader(sample(30, 31, 16 + code))
        var row = r.next_view().value()
        var n = 0
        with assert_raises(contains="opcode"):
            for _ in row.cigar():
                n += 1
                break
        assert_equal(n, 0)
        with assert_raises(contains="opcode"):
            _ = query(row.cigar())
        var cursor = row.cigar().cursor()
        var caught = False
        try:
            while case .some(op) = cursor.next_op():
                n += op.length
        except err:
            caught = True
            assert_true(err.kind == .invalid_opcode)
            assert_equal(err.index, 1)
            assert_equal(err.observed, code)
        assert_true(caught)
        assert_equal(n, 1)
        with assert_raises(contains="opcode"):
            _ = cursor.next_op()


def test_length_mismatch() raises:
    var r = reader(sample(30, 31, 18))  # 1M1D consumes one base for two stored
    var row = r.next_view().value()
    var n = 0
    with assert_raises(contains="lengths differ"):
        for _ in row.cigar():
            n += 1
    assert_equal(n, 0)
    var oc = row.cigar().cursor()
    var caught = False
    try:
        while case .some(op) = oc.next_op():
            n += op.length
    except err:
        caught = True
        assert_true(err.kind == .query_length)
        assert_equal(err.index, 2)
        assert_equal(err.expected, 2)
        assert_equal(err.observed, 1)
    assert_true(caught)
    assert_equal(n, 2)
    with assert_raises(contains="lengths differ"):
        _ = oc.next_op()


def test_owned_failures_and_bulk_rollback() raises:
    var r = reader(sample(30, 94, 31))
    var saved = r.next_record()
    ref row = saved.value()
    var scores: List[Byte] = [42]
    var ops: List[CigarOp] = [CigarOp(7, CigarKind.MATCH)]
    assert_equal(row.phred(0), Byte(30))
    assert_equal(row.cigar()[0].kind, CigarKind.MATCH)
    with assert_raises(contains="quality"):
        row.quality().decode_into(scores)
    with assert_raises(contains="opcode"):
        row.cigar().decode_into(ops)
    assert_equal(len(scores), 1)
    assert_equal(scores[0], Byte(42))
    assert_equal(len(ops), 1)
    assert_equal(ops[0].length, 7)
    var qc = row.quality().cursor()
    var oc = row.cigar().cursor()
    assert_equal(qc.next_score().value(), Byte(30))
    assert_equal(oc.next_op().value().length, 1)
    with assert_raises(contains="quality"):
        _ = qc.next_score()
    with assert_raises(contains="opcode"):
        _ = oc.next_op()
    var n = 0
    with assert_raises(contains="quality"):
        for _ in row.quality():
            n += 1
    with assert_raises(contains="opcode"):
        for _ in row.cigar():
            n += 1
    assert_equal(n, 0)


def test_malformed_cg() raises:
    var data = sample()
    data[34] = 36
    data[38] = 35
    data.extend([67, 71, 66, 73])
    put(data, 3)
    put(data, 16)  # two words short
    var r = reader(data)
    var row = r.next_view().value()
    with assert_raises(contains="Truncated"):
        _ = row.cigar()
    assert_equal(row.quality()[1], Byte(31))


def check_long[A: Alignment](ref row: A, expected: Int) raises:
    var ops = row.cigar()
    var n = 0
    for op in ops:
        assert_equal(
            op.kind, CigarKind.MATCH if n % 2 == 0 else CigarKind.INSERTION
        )
        n += op.length
    assert_equal(n, expected)
    var cursor = ops.cursor()
    n = 0
    while case .some(op) = cursor.next_op():
        assert_equal(op.kind, ops[n].kind)
        n += 1
    assert_equal(n, expected)


def test_long_and_inline() raises:
    var bam = BamReader(ROOT + "long.bam", capacity=1)
    var row = bam.next_view().value()
    check_long(row, 65536)
    var saved = row.to_record()
    check_long(saved, 65536)
    var other = BamReader(ROOT + "edges.bam", capacity=1)
    _ = other.next_view()
    check_long(other.next_view().value(), 65535)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
