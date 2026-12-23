"""Count primary mapped records in SAM or BGZF-compressed BAM."""

from blazeseq import Alignment, BamReader, SamReader
from std.sys import argv


def selected[A: Alignment](ref row: A) -> Bool:
    var flags = row.flags()
    return flags.is_primary() and not flags.is_unmapped()


def main() raises:
    if len(argv()) != 3:
        raise Error("Usage: checked_alignments.mojo sam|bam PATH")
    var mode = String(argv()[1])
    var path = String(argv()[2])
    var total = 0
    var mapped = 0
    if mode == "bam":
        var reader = BamReader(path)
        while case .some(row) = reader.next_view():
            total += 1
            mapped += Int(selected(row))
    elif mode == "sam":
        var reader = SamReader(path)
        while case .some(row) = reader.next_view():
            total += 1
            mapped += Int(selected(row))
    else:
        raise Error("Expected sam or bam")
    print("Alignments", total, "primary mapped", mapped)
