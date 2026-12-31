from blazeseq import DelimitedReader, BytesIO


def main() raises:
    var reader = DelimitedReader(BytesIO("x\ny\n"))
    var row = reader.next_view().value().copy()
    _ = reader.next_view()
    print(row.num_fields())
