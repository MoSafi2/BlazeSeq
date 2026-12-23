from blazeseq import BamReader


def main() raises:
    var reader = BamReader("reads.bam")
    var records = reader.header().records()
    _ = reader.next_view()
    print(records.__next__().kind())
