from std.sys import argv
from blazeseq import FastqReader

def main() raises:
    var reader = FastqReader(String(argv()[1]))
    for record in reader.records():
        print(record.id(), len(record))
