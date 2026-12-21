from std.sys import argv
from blazeseq import FastaReader

def main() raises:
    var reader = FastaReader(String(argv()[1]), capacity=65536, max_capacity=65536)
    while case .some(header) = reader.next_header():
        if header == "skip":
            reader.skip_sequence()
            continue
        print(header)
        var size = 0
        while case .some(chunk) = reader.next_chunk():
            size += len(chunk)
        print(size)
