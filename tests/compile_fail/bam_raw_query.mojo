from blazeseq import BamReader, Index, BytesIO


def main() raises:
    var r = BamReader(decoded=BytesIO("raw"))
    _ = r.query(Index("reads.bam.bai"), "chr1", 0, 100)
