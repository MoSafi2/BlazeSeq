from std.sys import argv
from blazeseq import FastqReader


def main() raises:
    var args = argv()
    if len(args) != 2:
        raise Error("Expected one FASTQ path")

    var reads = FastqReader(String(args[1]))
    while case .some(batch) = reads.next_batch(2):
        print(len(batch), batch.seq_len())
