"""Count records and bases in a plain or gzip FASTQ file."""

from std.sys import argv
from blazeseq import FastqReader


def main() raises:
    var args = argv()
    if len(args) != 2:
        raise Error("Expected one FASTQ path")
    var reader = FastqReader(String(args[1]))
    var reads = 0
    var bases = 0
    while case .some(row) = reader.next_view():
        reads += 1
        bases += len(row)
    print(reads, bases)
