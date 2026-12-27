from blazeseq import BamReader


def main() raises:
    var reader = BamReader("reads.bam")
    var bases = reader.next_view().value().sequence()
    _ = reader.next_view()
    print(bases)
