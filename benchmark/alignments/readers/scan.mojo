"""BAM record benchmark only. The framing path bypasses record validation."""

from blazeseq import BamReader
from std.sys import argv


@fieldwise_init
struct Tag(ImplicitlyCopyable):
    var key: Int
    var kind: Byte
    var value: Int
    var size: Int


@fieldwise_init
struct Op(ImplicitlyCopyable):
    var code: Byte
    var length: Int


struct Decoded(Movable):
    # Reuse one fully materialized record. Z payloads share a string arena.
    var core: Array[Int, 7]
    var name: List[Byte]
    var sequence: List[Byte]
    var quality: List[Byte]
    var cigar: List[Op]
    var tags: List[Tag]
    var strings: List[Byte]

    def __init__(out self):
        self.core = Array[Int, 7](fill=0)
        self.name = List[Byte]()
        self.sequence = List[Byte]()
        self.quality = List[Byte]()
        self.cigar = List[Op]()
        self.tags = List[Tag]()
        self.strings = List[Byte]()

    @inline(.never)
    def read(mut self, mut reader: BamReader) raises -> Bool:
        var item = reader.next_view()
        if not item:
            return False
        ref row = item.value()
        self.core = [
            row.reference_id().or_else(-1),
            row.position().or_else(-1),
            Int(row.flags().bits),
            Int(row.mapping_quality().or_else(255)),
            row.mate_reference_id().or_else(-1),
            row.mate_position().or_else(-1),
            row.template_length(),
        ]
        self.name.clear()
        self.name.extend(row.qname().as_bytes())
        self.sequence.clear()
        var bases = row.sequence()
        for i in range(len(bases)):
            self.sequence.append(bases[i])
        self.quality.clear()
        var scores = row.quality()
        for i in range(len(scores)):
            self.quality.append(scores[i])
        self.cigar.clear()
        for op in row.cigar():
            self.cigar.append(Op(op.kind.code, op.length))
        self.tags.clear()
        self.strings.clear()
        for tag in row.tags():
            var key = tag.name().as_bytes()
            var kind = tag.kind().as_bytes()[0]
            var n = 0
            var value: Int
            if kind == 90:
                var s = tag.as_string().as_bytes()
                value = len(self.strings)
                n = len(s)
                self.strings.extend(s)
            elif kind == 65:
                value = Int(tag.as_char())
            else:
                # The two pinned files contain only Z, A and integer tags.
                value = tag.as_int()
            self.tags.append(
                Tag(Int(key[0]) * 256 + Int(key[1]), kind, value, n)
            )
        return True


def main() raises:
    var args = argv()
    var reader = BamReader(
        args[1], workers=Int(args[2]), backend=.libdeflate, strict=True
    )
    var count = 0
    var total = 0
    if args[3] == "raw":
        # Internal lower bound, for checksum-pinned known-good files only.
        while True:
            if not len(reader._buffer):
                _ = reader._buffer.compact_and_fill()
                if not len(reader._buffer):
                    break
            var size = reader._word()
            if size < 32 or size > 2147483647:
                raise Error("Bad BAM size")
            reader._ensure(size, reader._maximum)
            total += len(reader._buffer.take(size))
            count += 1
    elif args[3] == "checked":
        while case .some(row) = reader.next_view():
            total += len(row._data)
            count += 1
    elif args[3] == "full":
        var dst = Decoded()
        while dst.read(reader):
            count += 1
            total += (
                len(dst.name)
                + len(dst.sequence)
                + len(dst.quality)
                + len(dst.cigar)
                + len(dst.tags)
                + dst.core[2]
                + dst.core[3]
            )
    else:
        raise Error("Unknown mode")
    print(count, total)
