"""Structured MM group parity for text, packed and materialized rows."""

from std.testing import TestSuite, assert_equal, assert_true, assert_raises
from blazeseq import (
    Alignment,
    AlignmentRecord,
    BaseModificationGroup,
    DecodedAlignment,
    MemoryReader,
    ModificationStatus,
    SamReader,
)
from test_boundaries import body, reader

comptime MM = "C+mh?,0,1;A-76792.,0;T+o;"
comptime ROW = "r\t4\t*\t0\t0\t*\t*\t0\t0\tACCCGT\t*"


def packed(reverse: Bool, mm: StringSpan) -> List[Byte]:
    var data = body()
    if reverse:
        data[14] = 20
    data[16] = 6
    data.append(0x12)
    data.append(Byte(0x44 if reverse else 0x22))
    data.append(0x48)
    for _ in range(6):
        data.append(255)
    data.extend("MMZ".as_bytes())
    data.extend(mm.as_bytes())
    data.append(0)
    return data^


def check(groups: List[BaseModificationGroup], reverse: Bool) raises:
    assert_equal(len(groups), 3)
    assert_equal(groups[0].base, Byte(67))
    assert_true(not groups[0].reverse_strand)
    assert_equal(groups[0].codes, "mh")
    assert_true(not groups[0].chebi_id)
    assert_true(groups[0].status == ModificationStatus.UNKNOWN)
    assert_equal(len(groups[0].positions), 2)
    assert_equal(groups[0].positions[0], 4 if reverse else 1)
    assert_equal(groups[0].positions[1], 2 if reverse else 3)
    assert_true(groups[1].reverse_strand)
    assert_equal(groups[1].codes, "")
    assert_equal(groups[1].chebi_id.value(), UInt32(76792))
    assert_true(groups[1].status == ModificationStatus.IMPLICIT)
    assert_equal(groups[1].positions[0], 5 if reverse else 0)
    assert_true(groups[2].status == ModificationStatus.UNSPECIFIED)
    assert_equal(len(groups[2].positions), 0)


def generic[A: Alignment](ref row: A, reverse: Bool) raises:
    if case .some(groups) = row.base_modifications():
        check(groups, reverse)
        var calls = 0
        for group in groups:
            calls += len(group.positions)
        assert_equal(calls, 3)
    else:
        raise Error("Missing MM tag")


def test_groups() raises:
    # Positions and group order compared against noodles-sam 0.96.0.
    for reverse in [False, True]:
        var row = String(ROW)
        if reverse:
            row = "r\t20\t*\t0\t0\t*\t*\t0\t0\tACGGGT\t*"
        var sam = SamReader(MemoryReader(row + "\tMM:Z:" + MM + "\n" + ROW))
        var bam = reader(packed(reverse, MM))
        var text = sam.next_view().value()
        var binary = bam.next_view().value()
        generic(text, reverse)
        generic(binary, reverse)
        generic(AlignmentRecord(text), reverse)
        generic(AlignmentRecord(binary), reverse)
        generic(DecodedAlignment(text), reverse)
        var decoded = DecodedAlignment(binary)
        generic(decoded, reverse)
        var saved = decoded.base_modifications()
        assert_true(sam.read_into(decoded))
        assert_true(not decoded.base_modifications())
        check(saved.value(), reverse)


def test_special_bases() raises:
    var r = SamReader(
        MemoryReader(
            "r\t4\t*\t0\t0\t*\t*\t0\t0\tacgRUN\t*\tMM:Z:N+n,0,2,1;C+m,0;U+X,0;A+4294967295,0;"
        )
    )
    var groups = r.next_view().value().base_modifications()
    ref g = groups.value()
    assert_equal(g[0].positions, [0, 3, 5])
    assert_equal(g[1].positions[0], 1)
    assert_equal(g[2].positions[0], 4)
    assert_equal(g[3].chebi_id.value(), UInt32(4294967295))
    var bam = reader(packed(True, "U+m,0;N+n,0,4;"))
    var reverse = bam.next_view().value().base_modifications()
    assert_equal(reverse.value()[0].positions[0], 0)
    assert_equal(reverse.value()[1].positions, [5, 0])


def test_absent_and_empty() raises:
    var r = SamReader(MemoryReader(ROW + "\n" + ROW + "\tMM:Z:"))
    assert_true(not r.next_view().value().base_modifications())
    assert_equal(len(r.next_view().value().base_modifications().value()), 0)
    var bam = reader(packed(False, ""))
    assert_equal(len(bam.next_view().value().base_modifications().value()), 0)
    var missing = SamReader(
        MemoryReader("r\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\tMM:Z:C+m,0;")
    )
    with assert_raises():
        _ = missing.next_view().value().base_modifications()


def test_invalid() raises:
    for mm in [
        ";",
        "C",
        "C+",
        "C+;",
        "c+m;",
        "X+m;",
        "C=m;",
        "C+1h;",
        "C+m1;",
        "C+m.?,0;",
        "C+m,",
        "C+m,;",
        "C+m,+1;",
        "C+m,-1;",
        "C+m,0",
        "C+m,3;",
        "C+m,0,2;",
        "C+m,0;A+m,1;",
        "C+4294967296;",
        "C+m,999999999999999999999;",
    ]:
        var sam = SamReader(MemoryReader(ROW + "\tMM:Z:" + mm))
        var bam = reader(packed(False, mm))
        var text = sam.next_view().value()
        var decoded = bam.next_decoded()
        with assert_raises():
            _ = text.base_modifications()
        with assert_raises():
            _ = decoded.value().base_modifications()
    var wrong = SamReader(MemoryReader(ROW + "\tMM:i:1"))
    var record = wrong.next_record()
    with assert_raises():
        _ = record.value().base_modifications()


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
