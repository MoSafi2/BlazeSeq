from blazeseq import FastqReader, BytesIO


def main() raises:
    var reader = FastqReader(BytesIO("@a\nC\n+\nI\n"))
    var row = reader.next_view().value()
    var sequence = row.sequence().as_bytes()
    sequence[0] = 65
