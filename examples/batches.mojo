from std.sys import argv
from blazeseq import FastqReader


def main() raises:
    var reads = FastqReader(String(argv()[1]))
    var count = 0
    while case .some(batch) = reads.next_batch(4096):
        count += len(batch)
    print(count)
