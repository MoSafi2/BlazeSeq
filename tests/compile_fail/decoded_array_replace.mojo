from blazeseq import BamReader, DecodedAlignment


def main() raises:
    var reader = BamReader("reads.bam")
    var row = DecodedAlignment()
    _ = reader.read_into(row)
    var values = row.tag("XY").value().as_array[DType.int16]()
    _ = reader.read_into(row)
    print(values[0])
