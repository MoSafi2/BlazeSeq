from blazeseq import FastaReader, BytesIO


def main() raises:
    var reader = FastaReader(BytesIO(">a\nA\n>b\nB\n"))
    var row = reader.next_view().value().copy()
    _ = reader.next_view()
    print(row.sequence())
