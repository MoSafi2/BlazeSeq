from blazeseq.fastq import FastqReader
from blazeseq.io import MemoryReader


def main() raises:
    var r = FastqReader(MemoryReader("@a\nA\n+\nI\n"))
    var row = r.next_view().value()
    var s = r^
    print(row.id(), Bool(s.next_record()))
