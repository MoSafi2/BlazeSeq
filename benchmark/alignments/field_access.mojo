"""Consume bounded BAM fields after inflation with observable checksums."""
from blazeseq import Alignment, BamReader, CigarOp, FileReader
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


def run[mode: Int](mut reader: BamReader[FileReader], owned: Bool) raises:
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


def main() raises:
    var args = argv()
    var reader = BamReader[FileReader](decoded=FileReader(Path(args[1])))
    var owned = args[3] == "record"
    if args[2] == "first":
        run[0](reader, owned)
    elif args[2] == "loops":
        run[1](reader, owned)
    elif args[2] == "cursor":
        run[2](reader, owned)
    else:
        raise Error("Expected first, loops or cursor")
