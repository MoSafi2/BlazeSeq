from blazeseq import FastqReader, MemoryReader


def main() raises:
    var reader = FastqReader(MemoryReader("@a\nC\n+\nI\n"))
    var views = reader.views()
    var row = views.__next__()
    _ = views.__next__()
    print(row.sequence())
