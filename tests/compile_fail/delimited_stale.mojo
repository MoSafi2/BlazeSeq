from blazeseq import DelimitedReader, MemoryReader


def main() raises:
    var reader = DelimitedReader(MemoryReader("x\ny\n"))
    var row = reader.next_view().value().copy()
    _ = reader.next_view()
    print(row.num_fields())
