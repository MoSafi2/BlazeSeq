"""Print IDs and lengths, propagating errors through the last record."""

from std.sys import argv
from blazeseq import FastqReader


def main() raises:
    var args = argv()
    if len(args) != 2:
        raise Error("Expected one FASTQ path")
    var reader = FastqReader(String(args[1]))
    while case .some(row) = reader.next_view():
        print(row.id(), len(row))
