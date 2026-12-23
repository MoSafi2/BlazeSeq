from blazeseq import SamReader, Index


def main() raises:
    var sam = SamReader("reads.sam.gz")
    _ = sam.query(Index("reads.sam.gz.csi"), "chr1", 0, 1)
