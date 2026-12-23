"""SAM field boundaries and checked integer decoding."""
from std.memory import pack_bits
from std.bit import count_trailing_zeros
from blazeseq.CONSTS import simd_width
from blazeseq.alignment.fields import _valid_sequence, _CigarStats, CigarKind
from blazeseq.alignment.tags import _TagNames, _hex
from blazeseq.errors import ParseContext
from blazeseq.io.fields import feature_score
from blazeseq.alignment.header import AlignmentHeader
from blazeseq.alignment.record import (
    _Slice,
    _Layout,
    _Core,
    _Storage,
    AlignmentFlags,
)


def _unsigned(d: Span[Byte, _], limit: Int) raises -> Int:
    if not len(d):
        raise Error("Expected an integer")
    var value = 0
    for b in d:
        if b < 48 or b > 57:
            raise Error("Invalid integer")
        value = value * 10 + Int(b) - 48
        if value > limit:
            raise Error("Integer outside SAM range")
    return value


def _tlen(d: Span[Byte, _]) raises -> Int:
    if d[0] == 45:
        return -_unsigned(d[1:], 2147483648)
    return _unsigned(d[1:] if d[0] == 43 else d, 2147483647)


def _optional(d: Span[Byte, _], field: _Slice) -> _Slice:
    if field.end == field.start + 1 and d[field.start] == 42:
        return _Slice(field.start, field.start)
    return field


def _check_cigar(data: Span[Byte, _], bases: Int) raises -> _CigarStats:
    var stats = _CigarStats(0, 0, 0)
    var i = 0
    while i < len(data):
        var start = i
        var count = 0
        while i < len(data) and 48 <= data[i] and data[i] <= 57:
            count = count * 10 + Int(data[i]) - 48
            if count > 2147483647:
                raise Error("Integer outside SAM range")
            i += 1
        if start == i or i == len(data):
            raise Error("Incomplete CIGAR operation")
        var kind = CigarKind(data[i])
        if not (
            kind.consumes_query()
            or kind.consumes_reference()
            or kind == CigarKind.HARD_CLIP
            or kind == CigarKind.PAD
        ):
            raise Error("Unknown CIGAR operation")
        stats.add(kind, count)
        i += 1
    if bases and stats.count and stats.query != bases:
        raise Error("CIGAR and SEQ lengths differ")
    return stats


def _number(data: Span[Byte, _], low: Int, high: Int) raises:
    if len(data) and data[0] == 45:
        _ = _unsigned(data[1:], -low)
    else:
        _ = _unsigned(data[1:] if len(data) and data[0] == 43 else data, high)


def _float(data: Span[Byte, _]) raises:
    # Reuse the decimal grammar, excluding the annotation missing-value marker.
    var value = feature_score(data, ParseContext(0, 0, 0))
    if not value or abs(value.value()) > 3.4028234663852886e38:
        raise Error("Invalid SAM float tag")


def _array(data: Span[Byte, _]) raises:
    if not len(data):
        raise Error("Missing SAM array subtype")
    var kind = data[0]
    var low = 0
    var high = 0
    match kind:
        case 99:  # c
            low, high = Int(Int8.min), Int(Int8.max)
        case 67:  # C
            high = Int(UInt8.max)
        case 115:  # s
            low, high = Int(Int16.min), Int(Int16.max)
        case 83:  # S
            high = Int(UInt16.max)
        case 105:  # i
            low, high = Int(Int32.min), Int(Int32.max)
        case 73:  # I
            high = Int(UInt32.max)
        case 102:  # f
            pass
        case _:
            raise Error("Invalid SAM array subtype")
    var i = 1
    while i < len(data):
        if data[i] != 44:
            raise Error("Expected comma in SAM array")
        i += 1
        var start = i
        while i < len(data) and data[i] != 44:
            i += 1
        if kind == 102:
            _float(data[start:i])
        else:
            _number(data[start:i], low, high)


def _check_tags[full: Bool](data: Span[Byte, _]) raises:
    var names = _TagNames()
    var i = 0
    while i < len(data):
        if len(data) - i < 5 or data[i + 2] != 58 or data[i + 4] != 58:
            raise Error("Expected TAG:TYPE:VALUE")
        comptime if full:
            names.add(data[i], data[i + 1])
        else:
            if not 33 <= data[i] <= 126 or not 33 <= data[i + 1] <= 126:
                raise Error("Invalid alignment tag name")
        var kind = data[i + 3]
        i += 5
        var start = i
        # Fuse the ASCII check with delimiter search. Z can contain spaces.
        i = _field_end[32](data, start)
        var value = data[start:i]
        match kind:
            case 65:  # A
                if len(value) != 1 or not 33 <= value[0] <= 126:
                    raise Error("Invalid SAM character tag")
            case 105:  # i
                # Fewer than ten decimal digits cannot overflow either bound.
                if full or len(value) >= 10:
                    _number(value, Int(Int32.min), Int(UInt32.max))
                elif not len(value):
                    raise Error("Missing SAM integer tag")
            case 102:  # f
                comptime if full:
                    _float(value)
                else:
                    if not len(value):
                        raise Error("Missing SAM float tag")
            case 72:  # H
                comptime if full:
                    _hex(value)
                else:
                    if len(value) % 2:
                        raise Error("Odd-length hex tag")
            case 66:  # B
                _array(value)
            case 90:  # Z
                pass
            case _:
                raise Error("Invalid SAM tag type")
        i += 1
        if i == len(data):
            raise Error("Empty SAM tag")


def _resolve(
    header: AlignmentHeader, name: Span[Byte, _], required: Bool
) raises -> Int:
    if len(name) and (name[0] == 42 or name[0] == 61):
        raise Error("Invalid SAM reference name")
    if not len(name) or (not required and not header.reference_count()):
        return -1
    var key = StringSpan(unsafe_from_utf8=name)
    if case .some(id) = header.reference_id(key):
        return id
    raise Error("Unknown SAM reference: ", key)


@inline(.always)
def _field_end[minimum: Byte = 33](d: Span[Byte, _], start: Int) raises -> Int:
    # Stop at the first non-printable byte. Later lanes may already be in
    # another field, including optional text where spaces are significant.
    var i = start
    while i + simd_width <= len(d):
        var v = d.unsafe_ptr().unsafe_load[width=simd_width](i)
        var mask = pack_bits(v.lt(minimum) | v.gt(126))
        if mask:
            i += Int(count_trailing_zeros(mask))
            if d[i] != 9:
                raise Error("Invalid SAM field byte")
            return i
        i += simd_width
    while i < len(d) and d[i] != 9:
        if d[i] < minimum or d[i] > 126:
            raise Error("Invalid SAM field byte")
        i += 1
    return i


def scan[
    decoded: Bool
](d: Span[Byte, _], header: AlignmentHeader, required: Bool,) raises -> _Layout:
    """Split only the required fields. Optional tags have no field count cap."""
    if not len(d) or d[0] == 64:
        raise Error("Expected SAM alignment")
    var f = Array[_Slice, 11](fill=_Slice(0, 0))
    var i = 0
    for j in range(11):
        var start = i
        i = _field_end(d, start)
        if start == i or (j < 10 and i == len(d)):
            raise Error("Expected 11 nonempty SAM fields")
        f[j] = _Slice(start, i)
        if i < len(d):
            i += 1
            if i == len(d):
                raise Error("Empty SAM field")

    if f[0].end > 254:
        raise Error("QNAME too long")
    for ch in f[0].get(d):
        if ch == 64:
            raise Error("Invalid QNAME")
    var bases = _optional(d, f[9])
    var scores = _optional(d, f[10])
    if (
        scores.end != scores.start
        and scores.end - scores.start != bases.end - bases.start
    ):
        raise Error("SEQ and QUAL lengths differ")
    if not _valid_sequence(bases.get(d)):
        raise Error("Invalid SEQ")
    var cigar = _optional(d, f[5])
    var stats = _check_cigar(cigar.get(d), bases.end - bases.start)
    var storage = _Storage.sam
    if i < len(d):
        _check_tags[decoded](d[i:])
        comptime if not decoded:
            storage = .sam_pending
    var reference = _optional(d, f[2])
    var mate = _optional(d, f[6])
    var ref_id = _resolve(header, reference.get(d), required)
    var mate_id = ref_id
    if mate.end == mate.start + 1 and d[mate.start] == 61:
        mate = reference
    else:
        mate_id = _resolve(header, mate.get(d), required)

    var flags = AlignmentFlags(UInt16(_unsigned(f[1].get(d), 65535)))
    var pos = _unsigned(f[3].get(d), 2147483647) - 1
    var mapq = Byte(_unsigned(f[4].get(d), 255))
    return _Layout(
        _optional(d, f[0]),
        reference,
        cigar,
        stats,
        mate,
        bases,
        scores,
        _Slice(i, len(d)),
        bases.end - bases.start,
        _Core(
            ref_id,
            mate_id,
            Int32(pos),
            Int32(_unsigned(f[7].get(d), 2147483647) - 1),
            Int32(_tlen(f[8].get(d))),
            flags,
            mapq,
            storage,
        ),
    )


def add_header_line(
    mut header: AlignmentHeader, line: Span[Byte, _], offset: Int
) raises:
    """Validate and retain one SAM header line without its terminator."""
    if len(line) < 3 or line[0] != 64 or (len(line) > 3 and line[3] != 9):
        raise Error("Invalid SAM header line")
    if line[1] == 67 and line[2] == 79:  # @CO has free-form text
        header._lines.append(_Slice(offset, offset + len(line)))
        return
    var hd = line[1] == 72 and line[2] == 68
    var sq = line[1] == 83 and line[2] == 81
    var rg = line[1] == 82 and line[2] == 71
    var pg = line[1] == 80 and line[2] == 71
    if not (hd or sq or rg or pg):
        raise Error("Unknown SAM header record")
    if hd and header.line_count():
        raise Error("@HD must be first")
    var name = _Slice(0, 0)
    var length = 0
    if line[len(line) - 1] == 9:
        raise Error("Empty SAM header field")
    var duplicate = False
    var tags = _TagNames()
    var i = 4
    while i < len(line):
        var start = i
        while i < len(line) and line[i] != 9:
            i += 1
        var field = line[start:i]
        if len(field) < 4 or field[2] != 58:
            raise Error("Invalid SAM header field")
        duplicate = tags.mark(field[0], field[1]) or duplicate
        var value = field[3:]
        if (sq and field[0] == 83 and field[1] == 78) or (
            (rg or pg) and field[0] == 73 and field[1] == 68
        ):
            for c in value:
                if Int(c) < (33 if sq else 32) or c > 126:
                    raise Error("Invalid SAM header identifier")
            name = _Slice(offset + start + 3, offset + i)
        elif sq and field[0] == 76 and field[1] == 78:
            length = _unsigned(value, 2147483647)
        elif hd and field[0] == 86 and field[1] == 78:
            var dot = 0
            while dot < len(value) and value[dot] != 46:
                dot += 1
            if dot == 0 or dot + 1 >= len(value):
                raise Error("Invalid @HD version")
            var major = UInt32(_unsigned(value[:dot], 4294967295))
            var minor = UInt32(_unsigned(value[dot + 1 :], 4294967295))
            # The first VN selects the parser policy even when legacy
            # headers repeat VN. Lookup still returns the last value.
            if not header._version:
                header._allow_duplicate_fields = major < 1 or (
                    major == 1 and minor < 6
                )
            header._version = (major, minor)
        i += 1
    if hd and not header._version:
        raise Error("Missing @HD version")
    if duplicate and not header._allow_duplicate_fields:
        raise Error("Duplicate SAM header field")
    if sq:
        header._add_reference(name, length)
        header._sequences.append(header.line_count())
    elif rg or pg:
        if name.start == name.end:
            raise Error("Missing SAM header ID")
        var key = String(unsafe_from_utf8=name.get(Span(header._bytes)))
        var index = header.line_count()
        if rg:
            if header.read_groups.insert(key^, index):
                raise Error("Duplicate @RG ID")
        elif header.programs.insert(key^, index):
            raise Error("Duplicate @PG ID")
    header._lines.append(_Slice(offset, offset + len(line)))
