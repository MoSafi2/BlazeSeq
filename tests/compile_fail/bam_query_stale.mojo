from blazeseq import BamReader


def main() raises:
    var reader = BamReader("reads.bam")
    var query = reader.query("chr1", 0, 100)
    var bases = query.next_view().value().sequence()
    _ = query.next_view()
    print(bases)
