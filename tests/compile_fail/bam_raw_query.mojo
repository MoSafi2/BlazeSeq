from blazeseq import BamReader, Index, MemoryReader


def main() raises:
    var r = BamReader(decoded=MemoryReader("raw"))
    _ = r.query(Index("reads.bam.bai"), "chr1", 0, 100)
