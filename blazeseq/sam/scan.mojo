"""SAM field boundaries and checked integer decoding."""
from blazeseq.alignment.header import AlignmentHeader
from blazeseq.alignment.record import _Slice, _Layout, AlignmentFlags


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


def _letter(c: Byte) -> Bool:
    return (65 <= c and c <= 90) or (97 <= c and c <= 122)


def _check_cigar(data: Span[Byte, _], bases: Int) raises:
    if not len(data):
        return
    var i = 0
    var consumed = 0
    while i < len(data):
        var start = i
        while i < len(data) and 48 <= data[i] and data[i] <= 57:
            i += 1
        if start == i or i == len(data):
            raise Error("Incomplete CIGAR operation")
        var count = _unsigned(data[start:i], 2147483647)
        var code = data[i]
        # M I S = X consume query bases; D N H P do not.
        if code == 77 or code == 73 or code == 83 or code == 61 or code == 88:
            consumed += count
        elif code != 68 and code != 78 and code != 72 and code != 80:
            raise Error("Unknown CIGAR operation")
        i += 1
    if bases and consumed != bases:
        raise Error("CIGAR and SEQ lengths differ")


def _check_tags(data: Span[Byte, _]) raises:
    # Validate framing only. Preserve the value bytes, including spaces in Z.
    var i = 0
    while i < len(data):
        if len(data) - i < 5 or data[i + 2] != 58 or data[i + 4] != 58:
            raise Error("Expected TAG:TYPE:VALUE")
        if not _letter(data[i]) or not (
            _letter(data[i + 1]) or (48 <= data[i + 1] and data[i + 1] <= 57)
        ):
            raise Error("Invalid SAM tag name")
        var kind = data[i + 3]
        if (
            kind != 65
            and kind != 105
            and kind != 102
            and kind != 90
            and kind != 72
            and kind != 66
        ):
            raise Error("Invalid SAM tag type")
        i += 5
        while i < len(data) and data[i] != 9:
            i += 1
        i += 1
        if i == len(data):
            raise Error("Empty SAM tag")


def scan[o: ImmOrigin](d: Span[Byte, o]) raises -> _Layout:
    """Split only the required fields. Optional tags have no field count cap."""
    if not len(d) or d[0] == 64:
        raise Error("Expected SAM alignment")
    var f = Array[_Slice, 11](fill=_Slice(0, 0))
    var i = 0
    for j in range(11):
        var start = i
        while i < len(d) and d[i] != 9:
            # Required fields are printable ASCII without whitespace.
            if d[i] < 33 or d[i] > 126:
                raise Error("Invalid SAM field byte")
            i += 1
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
    for ch in bases.get(d):
        if not _letter(ch) and ch != 61 and ch != 46:
            raise Error("Invalid SEQ")
    var cigar = _optional(d, f[5])
    _check_cigar(cigar.get(d), bases.end - bases.start)
    _check_tags(d[i:])
    var reference = _optional(d, f[2])
    var mate = _optional(d, f[6])
    if mate.end == mate.start + 1 and d[mate.start] == 61:
        mate = reference

    return _Layout(
        _optional(d, f[0]),
        reference,
        cigar,
        mate,
        bases,
        scores,
        _Slice(i, len(d)),
        AlignmentFlags(UInt16(_unsigned(f[1].get(d), 65535))),
        _unsigned(f[3].get(d), 2147483647) - 1,
        Byte(_unsigned(f[4].get(d), 255)),
        _unsigned(f[7].get(d), 2147483647) - 1,
        _tlen(f[8].get(d)),
        bases.end - bases.start,
        False,
    )


def add_header_line(mut header: AlignmentHeader, line: Span[Byte, _]) raises:
    if len(line) < 3 or line[0] != 64 or (len(line) > 3 and line[3] != 9):
        raise Error("Invalid SAM header line")
    if line[1] == 83 and line[2] == 81:  # @SQ
        var name = String()
        var length = 0
        var i = 4
        while i < len(line):
            var start = i
            while i < len(line) and line[i] != 9:
                i += 1
            var field = line[start:i]
            if len(field) < 4 or field[2] != 58:
                raise Error("Invalid @SQ field")
            var value = field[3:]
            if field[0] == 83 and field[1] == 78:
                if name.byte_length():
                    raise Error("Duplicate SN")
                for c in value:
                    if c < 33 or c > 126:
                        raise Error("Invalid reference name")
                name = String(unsafe_from_utf8=value)
            elif field[0] == 76 and field[1] == 78:
                if length:
                    raise Error("Duplicate LN")
                length = _unsigned(value, 2147483647)
                if length == 0:
                    raise Error("Invalid reference length")
            i += 1
        header._add_reference(name^, length)
    header.lines.append(List(line))
