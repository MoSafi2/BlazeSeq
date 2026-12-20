from blazeseq.fastq import FastqReader
from blazeseq.io import MemoryReader


def main() raises:
    var r = FastqReader(MemoryReader("@a\nA\n+\nI\n"))
    for x, y in r.views().zip(r.views()):
        print(len(x), len(y))
