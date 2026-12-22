"""Sum BAM scores and operations from BGZF files or pre-inflated bodies."""
from blazeseq import Alignment, BamReader, CigarOp, FileReader
from blazeseq.io import Reader
from std.pathlib import Path
from std.sys import argv


def op_value(op: CigarOp) -> Int:
    return op.length * 256 + Int(op.kind.code)


def consume[mode: Int, A: Alignment](ref row: A) raises -> Int:
    var scores = row.quality()
    var ops = row.cigar()
    var total = 0
    comptime if mode == 0:
        if len(scores):
            total += Int(scores[0])
        if len(ops):
            total += op_value(ops[0])
    elif mode == 1:
        for q in scores:
            total += Int(q)
        for op in ops:
            total += op_value(op)
    else:
        var sc = scores.cursor()
        var oc = ops.cursor()
        while case .some(q) = sc.next_score():
            total += Int(q)
        while case .some(op) = oc.next_op():
            total += op_value(op)
    return total


def run[mode: Int, R: Reader](mut reader: BamReader[R], owned: Bool) raises:
    var count = 0
    var total = 0
    if owned:
        var record = reader.Record()
        while reader.read_into(record):
            total += consume[mode](record)
            count += 1
    else:
        while case .some(row) = reader.next_view():
            total += consume[mode](row)
            count += 1
    print(count, total)


def measure[
    R: Reader
](mut reader: BamReader[R], mode: String, owned: Bool) raises:
    if mode == "first":
        run[0](reader, owned)
    elif mode == "loops":
        run[1](reader, owned)
    elif mode == "cursor":
        run[2](reader, owned)
    else:
        raise Error("Expected first, loops or cursor")


def main() raises:
    var args = argv()
    var owned = args[3] == "record"
    if not owned and args[3] != "view":
        raise Error("Expected view or record")
    if args[1].endswith(".bam"):
        var reader = BamReader(args[1])
        measure(reader, args[2], owned)
    else:
        var reader = BamReader[FileReader](decoded=FileReader(Path(args[1])))
        measure(reader, args[2], owned)
