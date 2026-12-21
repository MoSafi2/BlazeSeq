from std.sys import argv
from blazeseq import FastqReader

def main() raises:
    var reader = FastqReader[check_ascii=True, check_quality=True](
        String(argv()[1]), schema="sanger", threads=4, capacity=262144
    )
    while case .some(row) = reader.next_view():
        print(row.id(), len(row))
