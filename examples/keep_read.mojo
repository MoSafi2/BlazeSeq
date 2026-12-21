from std.sys import argv
from blazeseq import FastqReader


def main() raises:
    var args = argv()
    if len(args) != 2:
        raise Error("Expected one FASTQ path")

    var reads = FastqReader(String(args[1]))
    if case .some(first) = reads.next_record():
        if case .some(second) = reads.next_view():
            print(first.id(), second.id())
