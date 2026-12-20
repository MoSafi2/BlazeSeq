from blazeseq.fastq import FastqReader
from std.sys import argv


def main() raises:
    var reader = FastqReader(String(argv()[1]))
    while case .some(row) = reader.next_view():
        print(row.id(), len(row))

    var second = FastqReader(String(argv()[1]))
    for index, row in second.views().enumerate():
        print(index, row.sequence())
