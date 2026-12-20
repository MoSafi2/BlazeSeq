from blazeseq.fastq import FastqReader
from blazeseq.io import MemoryReader


def main() raises:
    var r = FastqReader(MemoryReader("@a\nA\n+\nI\n"))
    var row = r.next_view().value()
    r.src.reader.grow_buffer(4, 1000000)
    print(row.id())
