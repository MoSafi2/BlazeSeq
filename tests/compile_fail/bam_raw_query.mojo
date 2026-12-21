from blazeseq import BamReader, BamIndex, MemoryReader


def main() raises:
    var r = BamReader(decoded=MemoryReader("raw"))
    _ = r.query(BamIndex("reads.bam.bai"), "chr1", 0, 100)
