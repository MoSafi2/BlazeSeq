"""Inspect a FASTQ batch without copying individual records."""

from std.sys import argv

from blazeseq import FastqReader


def main() raises:
    var args = argv()
    if len(args) != 2:
        raise Error("Expected a FASTQ path")
    var reader = FastqReader(String(args[1]))
    var batches = reader.batches(max_records=4096)
    while case .some(batch) = batches.next_batch():
        var bases = 0
        for row in batch:
            bases += len(row)
        print(batch[0].id(), len(batch), "reads,", bases, "bases")
