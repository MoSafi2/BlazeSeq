from blazeseq.fastq import FastqReader
from blazeseq.io import BytesIO


def main() raises:
    var r = FastqReader(BytesIO("@a\nA\n+\nI\n"))
    var row = r.next_view().value()
    r.src.reader.grow_buffer(4, 1000000)
    print(row.id())
