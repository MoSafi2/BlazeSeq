from blazeseq import FastqReader, BytesIO


def main() raises:
    var reader = FastqReader(BytesIO("@a\nC\n+\nI\n"))
    var views = reader.views()
    var row = views.__next__()
    _ = views.__next__()
    print(row.sequence())
