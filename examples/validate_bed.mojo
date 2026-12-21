from std.sys import argv
from blazeseq import BedReader

def main() raises:
    var reader = BedReader[6](String(argv()[1]))
    while case .some(row) = reader.next_view():
        print(row.chrom(), row.chrom_end())
        row.validate()
