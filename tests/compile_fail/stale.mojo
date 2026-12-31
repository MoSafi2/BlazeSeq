from blazeseq.fastq import FastqReader
from blazeseq.io import BytesIO


def main() raises:
    var reader = FastqReader(BytesIO("@a\nC\n+\nI\n"))
    var row = reader.next_view().value()
    _ = reader.next_view()
    print(row.id())
