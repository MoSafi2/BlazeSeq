from blazeseq.fastq import FastqReader
from blazeseq.io import BytesIO


def main() raises:
    var r = FastqReader(BytesIO("@a\nA\n+\nI\n"))
    var opt = r.next_record()
    var rec = opt.take()
    var v = rec.sequence()
    _ = r.read_into(rec)
    print(v)
