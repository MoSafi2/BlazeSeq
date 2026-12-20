from blazeseq import FastqReader, MemoryReader


def main() raises:
    var reader = FastqReader(MemoryReader("@a\nC\n+\nI\n"))
    var row = reader.next_view().value()
    var sequence = row.sequence().as_bytes()
    sequence[0] = 65
