"""Emit ordered alignment keys for the indexed differential check."""

from blazeseq import BamReader
from std.sys import argv


def main() raises:
    var args = argv()
    var reader = BamReader(args[1], workers=Int(args[4]))
    reader.load_index(args[1] + args[2])
    for i in range(5, len(args), 2):
        var hits = reader.query(args[3], Int(args[i]), Int(args[i + 1]))
        while case .some(row) = hits.next_view():
            print(row.qname(), row.flags().bits, row.position().or_else(-1) + 1)
        print("#")
