from blazeseq import SamReader, SamIndex


def main() raises:
    var sam = SamReader("reads.sam.gz")
    _ = sam.query(SamIndex("reads.sam.gz.csi"), "chr1", 0, 1)
