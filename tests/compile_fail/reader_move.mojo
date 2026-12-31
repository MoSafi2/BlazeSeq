from blazeseq.fastq import FastqReader
from blazeseq.io import BytesIO


def main() raises:
    var r = FastqReader(BytesIO("@a\nA\n+\nI\n"))
    var row = r.next_view().value()
    var s = r^
    print(row.id(), Bool(s.next_record()))
