"""Count records and bases using the grouped SIMD scanner."""
from std.sys import argv
from blazeseq import FastqReader
from blazeseq.CONSTS import KB


def main() raises:
    var parser = FastqReader(argv()[1], capacity=256 * KB)
    var total_reads = 0
    var total_base_pairs = 0
    while case .some(record) = parser.next_view():
        total_reads += 1
        total_base_pairs += len(record)
    print(total_reads, total_base_pairs)
