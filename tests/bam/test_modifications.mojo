"""Structured MM group parity for text, packed and materialized rows."""

from std.testing import TestSuite, assert_equal, assert_true, assert_raises
from blazeseq.alignment.modifications import _lookup_modification
from blazeseq import (
    Alignment,
    AlignmentRecord,
    AlignmentView,
    BaseModificationGroup,
    DecodedAlignment,
    MemoryReader,
    FundamentalBase,
    ModificationCodes,
    ModificationErrorKind,
    ModificationStrand,
    ModificationStatus,
    SamReader,
    parse_base_modifications,
)
from test_boundaries import body, reader

comptime MM = "C+mh?,0,1;A-76792.,0;T+o;"
comptime ROW = "r\t4\t*\t0\t0\t*\t*\t0\t0\tACCCGT\t*"


def packed_bases(reverse: Bool) -> List[Byte]:
    var data = body()
    if reverse:
        data[14] = 20
    data[16] = 6
    data.append(0x12)
    data.append(Byte(0x44 if reverse else 0x22))
    data.append(0x48)
    for _ in range(6):
        data.append(255)
    return data^


def packed(reverse: Bool, mm: StringSpan) -> List[Byte]:
    var data = packed_bases(reverse)
    data.extend("MMZ".as_bytes())
    data.extend(mm.as_bytes())
    data.append(0)
    return data^


def check(groups: List[BaseModificationGroup], reverse: Bool) raises:
    assert_equal(len(groups), 3)
    assert_true(groups[0].base == FundamentalBase.C)
    assert_true(groups[0].strand == ModificationStrand.plus)
    guard case .letters(ref letters) = groups[0].codes else:
        raise Error("Expected letters")
    assert_equal(String(letters.text()), "mh")
    assert_true(groups[0].status == ModificationStatus.unknown)
    assert_equal(len(groups[0].positions), 2)
    assert_equal(groups[0].positions[0], 4 if reverse else 1)
    assert_equal(groups[0].positions[1], 2 if reverse else 3)
    assert_true(groups[1].strand == .minus)
    guard case .chebi(id) = groups[1].codes else:
        raise Error("Expected ChEBI")
    assert_equal(id, UInt32(76792))
    assert_true(groups[1].status == ModificationStatus.implicit)
    assert_equal(groups[1].positions[0], 5 if reverse else 0)
    assert_true(groups[2].status == ModificationStatus.omitted)
    assert_equal(len(groups[2].positions), 0)


def generic[A: Alignment](ref row: A, reverse: Bool) raises:
    check(
        parse_base_modifications(
            MM, row.sequence(), reverse=row.flags().is_reverse()
        ),
        reverse,
    )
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
        var from_view = text.base_modifications()
        var retained = AlignmentRecord(binary)
        var from_record = retained.base_modifications()
        _ = sam.next_view()
        var replacement_bam = reader(packed(False, MM))
        assert_true(replacement_bam.read_into(retained))
        check(from_view.value(), reverse)
        check(from_record.value(), reverse)
        var replacement = SamReader(MemoryReader(ROW))
        assert_true(replacement.read_into(decoded))
        assert_true(not decoded.base_modifications())
        check(saved.value(), reverse)


def test_standalone() raises:
    for reverse in [False, True]:
        var seq = String("ACGGGT" if reverse else "ACCCGT")
        check(parse_base_modifications(MM, seq, reverse=reverse), reverse)
        var data = List(seq.as_bytes())
        var mm = String(MM)
        var groups = parse_base_modifications(mm, Span(data), reverse=reverse)
        data.clear()
        mm.resize(0)
        check(groups, reverse)
    var calls = parse_base_modifications("N+n,0,1;U+m,0;", ".=t", reverse=False)
    assert_equal(calls[0].positions, [0, 2])
    assert_equal(calls[1].positions, [2])
    assert_equal(len(parse_base_modifications("", "AC", reverse=False)), 0)
    for absent in ["", "*"]:
        var empty = parse_base_modifications("C+m;", absent, reverse=False)
        assert_equal(len(empty[0].positions), 0)
        try:
            _ = parse_base_modifications("N+n,0;", absent, reverse=False)
        except e:
            assert_true(e.kind == .missing_sequence)
            assert_equal(e.byte_offset.value(), 4)
            continue
        raise Error("Missing sequence accepted for a position")


def test_standalone_sequence_validation() raises:
    # Validate beyond the last requested call and even for an empty MM value.
    for seq in ["A1", "A*", "A ", "A\t", "Aé", "A\x00"]:
        try:
            _ = parse_base_modifications("A+m,0;", seq, reverse=False)
        except e:
            assert_true(e.kind == .invalid_sequence)
            assert_true(not e.group_index and not e.byte_offset)
            continue
        raise Error("Invalid sequence accepted")
    var data: List[Byte] = [65, 255]
    try:
        _ = parse_base_modifications("", Span(data), reverse=True)
    except e:
        assert_true(e.kind == .invalid_sequence)
        return
    raise Error("Non-ASCII sequence accepted")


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
    guard case .chebi(id) = g[3].codes else:
        raise Error("Expected ChEBI")
    assert_equal(id, UInt32(4294967295))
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
    expect_error(missing.next_view().value(), .missing_sequence, 0, 4)
    var data = body()
    data.extend("MMZC+m;".as_bytes())
    data.append(0)
    var no_seq = reader(data)
    var groups = no_seq.next_view().value().base_modifications()
    assert_equal(len(groups.value()[0].positions), 0)


def test_codes() raises:
    for invalid in ["", "0", "h1", "m?", "é"]:
        with assert_raises():
            _ = ModificationCodes(invalid)
    var codes = ModificationCodes("mmX")
    var group = BaseModificationGroup(.C, .plus, .unknown, codes^, [0])
    var cloned = group.copy()
    guard case .letters(ref letters) = cloned.codes else:
        raise Error("Expected letters")
    assert_equal(String(letters.text()), "mmX")


def test_matching_and_order() raises:
    var mm = String("U+mmX,00;T-m,0;T-m,0;C+0;")
    var sam = SamReader(MemoryReader(ROW + "\tMM:Z:" + mm))
    var bam = reader(packed(False, mm))
    var rna = SamReader(
        MemoryReader("r\t4\t*\t0\t0\t*\t*\t0\t0\tACCCGu\t*\tMM:Z:" + mm)
    )
    var s = sam.next_view().value().base_modifications()
    var b = bam.next_view().value().base_modifications()
    var u = rna.next_view().value().base_modifications()
    for groups in [s.take(), b.take(), u.take()]:
        assert_equal(len(groups), 4)
        assert_true(groups[0].base == .U)
        assert_true(groups[1].base == .T)
        guard case .letters(ref letters) = groups[0].codes else:
            raise Error("Expected letters")
        assert_equal(String(letters.text()), "mmX")
        for i in range(3):
            assert_equal(groups[i].positions, [5])
        guard case .chebi(id) = groups[3].codes else:
            raise Error("Expected ChEBI")
        assert_equal(id, UInt32(0))


def expect_error[
    A: Alignment
](ref row: A, kind: ModificationErrorKind, group: Int, offset: Int) raises:
    try:
        _ = row.base_modifications()
    except e:
        assert_true(e.kind == kind, String(e))
        assert_equal(e.group_index.value(), group)
        assert_equal(e.byte_offset.value(), offset)
        return
    raise Error("Unexpected success")


def test_invalid() raises:
    comptime K = ModificationErrorKind
    for mm, kind, offset in [
        (";", K.invalid_base, 0),
        ("C", K.invalid_strand, 1),
        ("C+", K.invalid_codes, 2),
        ("C+;", K.invalid_codes, 2),
        ("c+m;", K.invalid_base, 0),
        ("X+m;", K.invalid_base, 0),
        ("C=m;", K.invalid_strand, 1),
        ("C+1h;", K.invalid_codes, 3),
        ("C+m1;", K.invalid_codes, 3),
        ("C+m.?,0;", K.invalid_status, 4),
        ("C+m,", K.invalid_delta, 4),
        ("C+m,;", K.invalid_delta, 4),
        ("C+m,+1;", K.invalid_delta, 4),
        ("C+m,-1;", K.invalid_delta, 4),
        ("C+m,0", K.invalid_terminator, 5),
        ("C+m,3;", K.position_out_of_range, 4),
        ("C+m,0,2;", K.position_out_of_range, 6),
        ("C+m,999;", K.position_out_of_range, 4),
        ("C+4294967296;", K.numeric_overflow, 11),
        ("C+m,9223372036854775807;", K.position_out_of_range, 4),
        ("C+m,9223372036854775808;", K.numeric_overflow, 22),
    ]:
        # Invalid second group. No partial result may escape.
        var value = String("A+m,0;", mm)
        var rejected = False
        try:
            _ = parse_base_modifications(value, "ACCCGT", reverse=False)
        except e:
            assert_true(e.kind == kind)
            assert_equal(e.group_index.value(), 1)
            assert_equal(e.byte_offset.value(), offset + 6)
            rejected = True
        assert_true(rejected)
        var sam = SamReader(MemoryReader(ROW + "\tMM:Z:" + value))
        var bam = reader(packed(False, value))
        var text = sam.next_view().value()
        var binary = bam.next_view().value()
        expect_error(text, kind, 1, offset + 6)
        expect_error(binary, kind, 1, offset + 6)
        expect_error(AlignmentRecord(text), kind, 1, offset + 6)
        expect_error(AlignmentRecord(binary), kind, 1, offset + 6)
        expect_error(DecodedAlignment(text), kind, 1, offset + 6)
        expect_error(DecodedAlignment(binary), kind, 1, offset + 6)


def wrong_type[A: Alignment](ref row: A) raises:
    try:
        _ = row.base_modifications()
    except e:
        assert_true(e.kind == .invalid_tag_type)
        assert_true(not e.group_index and not e.byte_offset)
        return
    raise Error("Wrong MM type accepted")


def test_tag_error() raises:
    var sam = SamReader(MemoryReader(ROW + "\tMM:i:1"))
    var data = body()
    data.extend("MMC".as_bytes())
    data.append(1)
    var bam = reader(data)
    var text = sam.next_view().value()
    var binary = bam.next_view().value()
    wrong_type(text)
    wrong_type(binary)
    wrong_type(AlignmentRecord(text))
    wrong_type(AlignmentRecord(binary))
    wrong_type(DecodedAlignment(text))
    wrong_type(DecodedAlignment(binary))


def check_legacy[A: Alignment](ref row: A, standard: Bool) raises:
    assert_equal(Bool(row.tag("MM")), standard)
    assert_true(Bool(row.tag("Mm")))
    assert_true(not row.tag("mm"))
    var groups = row.base_modifications()
    assert_equal(groups.value()[0].positions, [1] if standard else [0])
    # Probability tag selection is independent of the MM spelling.
    var ml = _lookup_modification(row.tags(), "ML", "Ml")
    assert_equal(String(ml.value().name()), "Ml" if standard else "ML")


def test_legacy_tags() raises:
    for text, binary, standard in [
        (
            "Mm:Z:A+m,0;\tML:B:C,9",
            "MmZA+m,0;\x00MLBC\x01\x00\x00\x00\x09",
            False,
        ),
        (
            "Mm:Z:A+m,0;\tMM:Z:C+m,0;\tMl:B:C,9",
            "MmZA+m,0;\x00MMZC+m,0;\x00MlBC\x01\x00\x00\x00\x09",
            True,
        ),
        (
            "MM:Z:C+m,0;\tMm:Z:bad\tMl:B:C,9",
            "MMZC+m,0;\x00MmZbad\x00MlBC\x01\x00\x00\x00\x09",
            True,
        ),
    ]:
        var sam = SamReader(MemoryReader(String(ROW, "\t", text)))
        var data = packed_bases(False)
        data.extend(binary.as_bytes())
        var bam = reader(data)
        var s = sam.next_view().value()
        var b = bam.next_view().value()
        check_legacy(s, standard)
        check_legacy(b, standard)
        check_legacy(AlignmentRecord(s), standard)
        check_legacy(AlignmentRecord(b), standard)
        check_legacy(DecodedAlignment(s), standard)
        check_legacy(DecodedAlignment(b), standard)


def test_legacy_precedence() raises:
    var sam = SamReader(
        MemoryReader(
            ROW
            + "\tMm:Z:A+m,0;\tMM:Z:\tMl:B:C,1\tML:i:2\n"
            + ROW
            + "\tMM:i:1\tMm:Z:A+m,0;\n"
            + ROW
            + "\tMm:Z:bad"
        )
    )
    var first = sam.next_view().value()
    assert_equal(len(first.base_modifications().value()), 0)
    assert_equal(
        _lookup_modification(first.tags(), "ML", "Ml").value().as_int(), 2
    )
    wrong_type(sam.next_view().value())
    expect_error(sam.next_view().value(), .invalid_base, 0, 0)
    var data = packed(False, "C+m,3;")
    data.extend("MmZA+m,0;\x00".as_bytes())
    var bam = reader(data)
    expect_error(bam.next_view().value(), .position_out_of_range, 0, 4)


def check_mn[
    A: Alignment
](ref row: A, expected: Optional[ModificationErrorKind]) raises:
    var groups: Optional[List[BaseModificationGroup]]
    try:
        groups = row.base_modifications()
    except e:
        assert_true(Bool(expected), String(e))
        assert_true(e.kind == expected.value(), String(e))
        assert_true(not e.group_index and not e.byte_offset)
        return
    assert_true(not expected)
    assert_equal(len(groups.value()), 1)


def check_mn_forms[
    o: ImmOrigin, h: ImmOrigin, e: Int
](
    row: AlignmentView[o, h, e], expected: Optional[ModificationErrorKind]
) raises:
    check_mn(row, expected)
    check_mn(AlignmentRecord(row), expected)
    check_mn(DecodedAlignment(row), expected)


def test_mn() raises:
    comptime K = ModificationErrorKind
    for missing in [False, True]:
        var row = String(ROW)
        if missing:
            row = "r\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*"
        for text, binary, invalid, mismatch in [
            ("i:6", "C\x06", False, False),
            ("i:0", "i\x00\x00\x00\x00", False, True),
            ("i:7", "S\x07\x00", False, True),
            ("i:5", "s\x05\x00", False, True),
            ("i:-1", "c", True, False),
            ("i:4294967295", "I", False, True),
            ("Z:6", "Z6\x00", True, False),
        ]:
            var expected: Optional[K] = None
            if invalid:
                expected = K.invalid_mn
            elif mismatch and not missing:
                expected = K.sequence_length_mismatch
            var sam = SamReader(
                MemoryReader(String(row, "\tMN:", text, "\tMm:Z:C+m;"))
            )
            var data = body() if missing else packed_bases(False)
            data.extend("MMZC+m;\x00MN".as_bytes())
            data.extend(binary.as_bytes())
            # Write raw 0xff bytes without UTF-8 encoding.
            if binary == "c" or binary == "I":
                for _ in range(1 if binary == "c" else 4):
                    data.append(255)
            var bam = reader(data)
            check_mn_forms(sam.next_view().value(), expected)
            check_mn_forms(bam.next_view().value(), expected)


def test_mn_validation_order() raises:
    var sam = SamReader(
        MemoryReader(
            ROW
            + "\tMN:Z:x\n"
            + ROW
            + "\tMM:i:1\tMN:Z:x\n"
            + ROW
            + "\tMM:Z:\tMN:i:7\n"
            + ROW
            + "\tMM:Z:bad\tMN:i:-1\n"
            + "r\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\tMM:Z:C+m,0;\tMN:i:6"
        )
    )
    assert_true(not sam.next_view().value().base_modifications())
    wrong_type(sam.next_view().value())
    check_mn(
        sam.next_view().value(), ModificationErrorKind.sequence_length_mismatch
    )
    check_mn(sam.next_view().value(), ModificationErrorKind.invalid_mn)
    expect_error(sam.next_view().value(), .missing_sequence, 0, 4)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
