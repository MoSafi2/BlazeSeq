from blazeseq import FastaReader, MemoryReader


def main() raises:
    var reader = FastaReader(MemoryReader(">a\nA\n>b\nB\n"))
    var row = reader.next_view().value().copy()
    _ = reader.next_view()
    print(row.sequence())
