from blazeseq.fastq import FastqReader
from blazeseq.io import BytesIO


def main() raises:
    var r = FastqReader(BytesIO("@a\nA\n+\nI\n"))
    var opt = r.next_batch()
    var b = opt.take()
    var v = b.get_ref(0)
    b.clear()
    print(v.id())
