from blazeseq import BamReader, Index


def main() raises:
    var reader = BamReader("reads.bam")
    var query = reader.query(Index("reads.bam.bai"), "chr1", 0, 100)
    var it = enumerate(query.views())
    var bases = it.__next__()[1].sequence()
    _ = it.__next__()
    print(bases)
