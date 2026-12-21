from blazeseq import Alignment, BamReader, DecodedAlignment


def bases[A: Alignment, src: ImmOrigin](ref[src] row: A) -> A.Sequence[src]:
    return row.sequence()


def main() raises:
    var reader = BamReader("reads.bam")
    var row = DecodedAlignment()
    _ = reader.read_decoded_into(row)
    var seq = bases(row)
    _ = reader.read_decoded_into(row)
    print(seq[0])
