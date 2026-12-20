from blazeseq.fastq import FastqReader
from blazeseq.io import MemoryReader


def main() raises:
    var reader = FastqReader(MemoryReader("@a\nC\n+\nI\n"))
    var row = reader.next_view().value()
    _ = reader.next_view()
    print(row.id())
