from blazeseq import BamReader, BamIndex


def main() raises:
    var reader = BamReader("reads.bam")
    var query = reader.query(BamIndex("reads.bam.bai"), "chr1", 0, 100)
    var it = query.views()
    var bases = it.__next__().sequence()
    _ = it.__next__()
    print(bases)
