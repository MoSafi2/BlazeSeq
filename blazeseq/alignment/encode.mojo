"""Checked record serialization. All fallible conversions precede output."""

from std.memory import bitcast
from std.sys import size_of
from .binary import put, size32
from .fields import _ALPHABET
from .header import AlignmentHeader
from .record import Alignment, _write_name, _write_field
from .tags import TagValue, _DTYPES, _subtype, _serialize_tag
from .reader import _ReaderRow, _EncodedRecord

from blazeseq.bam.record import _BamScalars


def _resolve(header: AlignmentHeader, name: StringSpan) raises -> Int:
    if not name:
        return -1
    if case .some(id) = header.reference_id(name):
        return id
    raise Error("Reference absent from output header")


def check[
    A: Alignment
](row: A, header: AlignmentHeader) raises -> Tuple[Int, Int]:
    """Validate an alignment against the output header and return reference
    and mate IDs.
    """
    comptime encoded = conforms_to(A, _ReaderRow) or conforms_to(
        A, _EncodedRecord
    )
    row.validate()
    var id = row.reference_id().or_else(-1)
    var mate = row.mate_reference_id().or_else(-1)
    comptime if encoded and not conforms_to(A, _BamScalars):
        id = -1
        mate = -1
    if id >= header.reference_count() or mate >= header.reference_count():
        raise Error("Invalid output reference ID")
    comptime if conforms_to(A, _BamScalars):
        return id, mate
    else:
        if id < 0:
            id = _resolve(header, String(row.reference_name()))
        if mate < 0:
            mate = _resolve(header, String(row.mate_reference_name()))
        return id, mate


struct _Text(Movable, Writer):
    var data: List[Byte]

    def __init__(out self):
        self.data = List[Byte]()

    def write_string(mut self, text: StringSpan):
        self.data.extend(text.as_bytes())


def sam[
    A: Alignment
](mut text: _Text, row: A, h: AlignmentHeader, id: Int, mate: Int) raises:
    """Encode one SAM row. Resolve both IDs against the output header before
    calling. For file output use `SamWriter`.
    """
    var name = row.qname()
    comptime assert conforms_to(type_of(name), Boolable)
    _write_name(text, name)
    text.write("\t", row.flags(), "\t")
    if id >= 0:
        text.write(h.reference(id).value().name)
    else:
        text.write("*")
    text.write(
        "\t",
        row.start().or_else(-1) + 1,
        "\t",
        row.mapping_quality().or_else(255),
        "\t",
    )
    _write_field(text, row.cigar().checked())
    text.write("\t")
    if mate < 0:
        text.write("*")
    elif mate == id:
        text.write("=")
    else:
        text.write(h.reference(mate).value().name)
    text.write(
        "\t",
        row.mate_start().or_else(-1) + 1,
        "\t",
        row.template_length(),
        "\t",
    )
    var seq = row.sequence()
    if not len(seq):
        text.data.append(42)
    for base in seq:
        text.data.append(base)
    text.data.append(9)
    var qual = row.quality()
    if not len(qual):
        text.data.append(42)
    for score in qual:
        text.data.append(score + 33)
    if not row._append_native_tags(text.data, False):
        var expanded = row._expanded_cigar()
        for tag in row.tags():
            if expanded and String(tag.name()) == "CG":
                continue
            var kind = String(tag.kind())
            if kind == "Z":
                var value = String(tag.as_string())
                for c in value.as_bytes():
                    if c < 32 or c > 126:
                        raise Error("Non-printable SAM string tag")
            if kind == "d":
                raise Error("Double tags cannot be represented in standard SAM")
            text.write("\t")
            _serialize_tag(tag, kind, text)
    text.write("\n")


def bam_header(mut dst: List[Byte], h: AlignmentHeader) raises:
    """Append the BAM header and ordered reference dictionary before any record
    bodies. Use `BamWriter` for a complete BGZF stream.
    """
    put[4](dst, 0x014D4142)
    var text = h.sam_bytes()
    size32(dst, len(text))
    dst.extend(Span(text))
    size32(dst, h.reference_count())
    for r in h.references():
        size32(dst, r.name.byte_length() + 1)
        dst.extend(r.name.as_bytes())
        dst.append(0)
        size32(dst, r.length)


def _bin(start: Int, end: Int) -> Int:
    for i in range(5):
        var shift = 14 + 3 * i
        if start >> shift == (end - 1) >> shift:
            return ((1 << (15 - 3 * i)) - 1) // 7 + (start >> shift)
    return 0


def _ops[A: Alignment](mut dst: List[Byte], row: A) raises:
    for op in row.cigar():
        if op.length > 0xFFFFFFF:
            raise Error("CIGAR run exceeds BAM limit")
        var code = 0
        while (
            code < 9
            and StringSpan("MIDNSHP=X").as_bytes()[code] != op.kind.code
        ):
            code += 1
        if code == 9:
            raise Error("Invalid BAM operation")
        put[4](dst, (op.length << 4) | code)


def _codes() -> Array[Byte, 256]:
    var result = Array[Byte, 256](fill=255)
    for i in range(16):
        var c = Int(StringSpan(_ALPHABET).as_bytes()[i])
        result[c] = Byte(i)
        if i:
            result[c + 32] = Byte(i)
    return result^


def _tag[T: TagValue](mut dst: List[Byte], tag: T) raises:
    dst.extend(String(tag.name()).as_bytes())
    var k = String(tag.kind()).as_bytes()[0]
    dst.append(k)
    if k == 90:
        dst.extend(String(tag.as_string()).as_bytes())
        dst.append(0)
    elif k == 72:
        dst.extend(String(tag.as_hex()).as_bytes())
        dst.append(0)
    elif k == 65:
        dst.append(tag.as_char())
    elif k == 102:
        put[4](dst, Int(bitcast[DType.uint32](Float32(tag.as_float()))))
    elif k == 100:
        put[8](dst, Int(bitcast[DType.int64](tag.as_float())))
    elif k == 66:
        var subtype = String(tag.subtype()).as_bytes()[0]
        dst.append(subtype)
        comptime for j in range(len(_DTYPES)):
            comptime d = _DTYPES[j]
            if subtype == _subtype[d]():
                var values = List[Scalar[d]]()
                tag.decode_array_into[d](values)
                size32(dst, len(values))
                for v in values:
                    comptime if d == DType.float32:
                        put[4](dst, Int(bitcast[DType.uint32](v)))
                    else:
                        put[size_of[Scalar[d]]()](dst, Int(v))
    else:
        var n = tag.as_int()
        if k == 99 or k == 67:
            dst.append(Byte(n))
        elif k == 115 or k == 83:
            put[2](dst, n)
        else:
            if k == 105 and n > 2147483647:
                dst[len(dst) - 1] = 73
            put[4](dst, n)


def bam[A: Alignment](mut dst: List[Byte], row: A, id: Int, mate: Int) raises:
    """Append a BAM record with reference and mate IDs from the output dictionary.
    Use `BamWriter` for compressed file output.
    """
    var name = String(row.qname())
    var seq = row.sequence()
    var n = len(seq)
    var start = row.start().or_else(-1)
    var span = row.reference_span()
    var count = len(row.cigar().checked())
    var long_ops = count > 65535
    var namesize = (name.byte_length() if name else 1) + 1
    if namesize > 255:
        raise Error("BAM query name too long")
    put[4](dst, 0)
    put[4](dst, id)
    put[4](dst, start)
    dst.append(Byte(namesize))
    dst.append(row.mapping_quality().or_else(255))
    put[2](
        dst,
        _bin(start, start + (1 if row.flags().is_unmapped() else max(1, span))),
    )
    put[2](dst, 2 if long_ops else count)
    put[2](dst, Int(row.flags().bits))
    size32(dst, n)
    put[4](dst, mate)
    put[4](dst, row.mate_start().or_else(-1))
    put[4](dst, row.template_length())
    if name:
        dst.extend(name.as_bytes())
    else:
        dst.append(42)
    dst.append(0)
    if long_ops:
        if n > 0xFFFFFFF or span > 0xFFFFFFF:
            raise Error("Long CIGAR placeholder overflow")
        put[4](dst, (n << 4) | 4)
        put[4](dst, (span << 4) | 3)
    else:
        _ops(dst, row)
    from std.builtin.globals import global_constant

    ref codes = global_constant[_codes()]()
    for i in range(0, n, 2):
        var hi = codes[Int(seq._byte_at(i))]
        var lo = codes[Int(seq._byte_at(i + 1))] if i + 1 < n else Byte(0)
        if hi > 15 or lo > 15:
            raise Error("Sequence cannot be represented in BAM")
        dst.append((hi << 4) | lo)
    if len(row.quality()):
        for q in row.quality():
            dst.append(q)
    else:
        dst.resize(len(dst) + n, 255)
    # A user CG on an S,N placeholder would be interpreted as a replacement CIGAR.
    if count == 2 and not row._expanded_cigar():
        var ops = row.cigar()
        if (
            ops[0].kind.code == 83
            and ops[0].length == n
            and ops[1].kind.code == 78
            and row.tag("CG")
        ):
            raise Error("CG conflicts with BAM placeholder")
    if long_ops or not row._append_native_tags(dst, True):
        var expanded = row._expanded_cigar()
        for tag in row.tags():
            if (long_ops or expanded) and String(tag.name()) == "CG":
                if expanded:
                    continue
                raise Error("CG conflicts with long CIGAR")
            _tag(dst, tag)
    if long_ops:
        dst.extend(StringSpan("CGBI").as_bytes())
        size32(dst, count)
        _ops(dst, row)
    var size = len(dst) - 4
    if size > 2147483647:
        raise Error("BAM record too large")
    for j in range(4):
        dst[j] = Byte(size >> (8 * j))
