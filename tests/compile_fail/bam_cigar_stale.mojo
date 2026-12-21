from blazeseq import BamReader


def main() raises:
    var reader = BamReader("reads.bam")
    var ops = reader.next_view().value().cigar().__iter__()
    _ = reader.next_view()
    print(ops.__next__())
