from blazeseq import BamReader


def main() raises:
    var r = BamReader("reads.bam")
    var pairs = r.next_view().value().aligned_pairs()
    _ = r.next_view()
    print(pairs.__next__().kind)
