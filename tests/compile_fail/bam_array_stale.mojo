from blazeseq import BamReader


def main() raises:
    var reader = BamReader("reads.bam")
    var values = (
        reader.next_view().value().tag("XY").value().as_array[DType.int16]()
    )
    _ = reader.next_view()
    print(values[0])
