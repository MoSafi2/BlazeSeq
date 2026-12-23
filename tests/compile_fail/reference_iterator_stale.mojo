from blazeseq import BamReader


def main() raises:
    var reader = BamReader("reads.bam")
    var records = reader.header().references()
    _ = reader.next_view()
    print(records.__next__().name)
