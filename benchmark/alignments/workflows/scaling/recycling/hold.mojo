"""Retain whole batches in bursts, consuming each burst in reverse order."""

from std.sys import argv
from blazeseq import AlignmentBatch, BamReader
from blaze import Summary


def main() raises:
    var args = argv()
    var stream = BamReader(args[1], workers=Int(args[3])).batches()
    var summary = Summary(args[2])
    var cap = Int(args[4])
    var held = List[AlignmentBatch](capacity=cap)
    while case .some(var batch) = stream.next_batch():
        held.append(batch^)
        if len(held) == cap:
            while len(held):
                var b = held.pop()
                for row in b:
                    summary.add(row)
    while len(held):
        var b = held.pop()
        for row in b:
            summary.add(row)
    summary.emit()
