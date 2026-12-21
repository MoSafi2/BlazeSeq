from blazeseq import SamReader, BamIndex


def main() raises:
    var sam = SamReader.open_bgzf("reads.sam.bgz")
    _ = sam.query(BamIndex("reads.bam.csi"), "chr1", 0, 1)
