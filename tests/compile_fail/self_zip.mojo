from blazeseq.fastq import FastqReader
from blazeseq.io import BytesIO


def main() raises:
    var r = FastqReader(BytesIO("@a\nA\n+\nI\n"))
    for x, y in r.views().zip(r.views()):
        print(len(x), len(y))
