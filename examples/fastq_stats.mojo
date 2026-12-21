from std.sys import argv
from blazeseq import FastqReader


def main() raises:
    var args = argv()
    if len(args) != 2:
        raise Error("Expected one FASTQ path")

    var reads = FastqReader(String(args[1]))
    var count = 0
    var bases = 0
    while case .some(read) = reads.next_view():
        count += 1
        bases += len(read)

    print("Reads:", count)
    print("Bases:", bases)
    if count:
        print("Mean length (bp):", Float64(bases) / Float64(count))
    else:
        print("Mean length (bp): undefined")
