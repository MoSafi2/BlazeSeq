"""Streaming BAM analysis using borrowed views. Outputs whitespace-separated tables."""

from std.sys import argv
from blazeseq import Alignment, BamReader, CigarKind

comptime Key = Tuple[Int, Int, Int]


struct Summary(Movable):
    var mode: Int
    var counts: List[Int]
    var bases: List[Int]
    var junctions: Dict[Key, Int]

    def __init__(out self, name: String) raises:
        self.counts = List[Int](length=2002, fill=0)
        self.bases = List[Int](length=4, fill=0)
        self.junctions = Dict[Key, Int]()
        if name == "flags":
            self.mode = 0
        elif name == "mapq":
            self.mode = 1
        elif name == "fragments":
            self.mode = 2
        elif name == "junctions":
            self.mode = 3
        elif name == "hp1":
            self.mode = 4
        elif name == "yield":
            self.mode = 5
        else:
            raise Error("Unknown workflow")

    @inline(.always)
    def add[A: Alignment](mut self, ref r: A) raises:
        var f = Int(r.flags().bits)
        ref c = self.counts
        if self.mode == 0:
            var i = 16 if f & 512 else 0
            c[i] += 1
            c[i + 4] += Int((f & 1024) != 0)
            c[i + 6] += Int((f & 4) == 0)
            if f & 0x900:
                c[i + (2 if f & 256 else 3)] += 1
                return
            c[i + 1] += 1
            c[i + 5] += Int((f & 1024) != 0)
            c[i + 7] += Int((f & 4) == 0)
            if f & 1:
                c[i + 8] += 1
                c[i + 9] += Int((f & 64) != 0)
                c[i + 10] += Int((f & 128) != 0)
                c[i + 11] += Int((f & 6) == 2)
                c[i + 13] += Int((f & 12) == 8)
                if (f & 12) == 0:
                    c[i + 12] += 1
                    if r.reference_id().or_else(
                        -1
                    ) != r.mate_reference_id().or_else(-1):
                        c[i + 14] += 1
                        c[i + 15] += Int(r.mapping_quality().or_else(255) >= 5)
        elif self.mode == 1:
            if (f & 0x900) == 0:
                c[256 if f & 4 else Int(r.mapping_quality().or_else(255))] += 1
        elif self.mode == 2:
            if (f & 0xF4F) == 0x43 and r.mapping_quality().or_else(0) >= 30:
                var n = abs(r.template_length())
                if n:
                    c[min(n, 2001)] += 1
        elif self.mode == 3:
            if f & 0x904:
                return
            var tid = r.reference_id().value()
            var pos = r.position().value()
            for op in r.cigar():
                if op.kind == CigarKind.SKIP:
                    ref count = self.junctions.setdefault(
                        (tid, pos, pos + op.length), 0
                    )
                    count += 1
                if op.kind.consumes_reference():
                    pos += op.length
        else:
            if self.mode == 5 and (
                f & 0xF04 or r.mapping_quality().or_else(0) < 20
            ):
                return
            var hp = 0
            if case .some(tag) = r.tag("HP"):
                hp = Int(tag.as_int())
            if self.mode == 4:
                c[0] += Int(hp == 1)
            else:
                var k = hp if 0 <= hp <= 2 else 3
                c[k] += 1
                self.bases[k] += r.sequence_length()

    def emit(self) raises:
        if self.mode == 0:
            for i in range(16):
                print(i, self.counts[i], self.counts[16 + i])
        elif self.mode <= 2:
            for i in range(len(self.counts)):
                if self.counts[i]:
                    print(i, self.counts[i])
        elif self.mode == 3:
            for k in self.junctions:
                print(k[0], k[1], k[2], self.junctions[k])
        elif self.mode == 4:
            print(self.counts[0])
        else:
            for i in range(4):
                print(i, self.counts[i], self.bases[i])


def main() raises:
    var args = argv()
    var r = BamReader(args[1], workers=Int(args[3]))
    var summary = Summary(args[2])
    if args[4] == "batch":
        var stream = r^.batches()
        while case .some(var batch) = stream.next_batch():
            for row in batch:
                summary.add(row)
    elif args[4] == "scalar":
        while case .some(row) = r.next_view():
            summary.add(row)
    else:
        raise Error("Expected batch or scalar")
    summary.emit()
