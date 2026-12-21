from blazeseq import BamReader, BamIndex


def main() raises:
    var reader = BamReader("reads.bam")
    var query = reader.query(BamIndex("reads.bam.bai"), "chr1", 0, 100)
    var bases = query.next_view().value().sequence()
    _ = query.next_view()
    print(bases)
