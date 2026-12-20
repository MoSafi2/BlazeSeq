from blazeseq.fastq import FastqReader
from blazeseq.io import MemoryReader


def main() raises:
    var r = FastqReader(MemoryReader("@a\nA\n+\nI\n"))
    var opt = r.next_record()
    var rec = opt.take()
    var v = rec.sequence()
    _ = r.read_into(rec)
    print(v)
