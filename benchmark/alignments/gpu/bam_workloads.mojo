"""Common per-record reference computations for CPU and GPU experiments."""
from blazeseq import BamView, SamView

comptime FILTER = 0
comptime GC = 1
comptime ALIGNED = 2
comptime SAM_GC = 3

@inline(.always)
def keep(flags: Int, mq: Int) -> UInt32:
    return UInt32((flags & 0x904) == 0 and mq >= 30 and mq != 255)


def reference[task: Int](r: BamView) raises -> UInt32:
    comptime if task == FILTER:
        return keep(Int(r.flags().bits), Int(r.mapping_quality().or_else(255)))
    elif task == GC:
        var total = UInt32(0)
        for base in r.sequence():
            total += UInt32(base == 67 or base == 71)
        return total
    else:
        var total = UInt32(0)
        for op in r.cigar():
            if op.kind.code == 77 or op.kind.code == 61 or op.kind.code == 88:
                total += UInt32(op.length)
        return total


def reference[task: Int](r: SamView) raises -> UInt32:
    var total = UInt32(0)
    for base in r.sequence():
        total += UInt32(base == 67 or base == 71 or base == 99 or base == 103)
    return total
