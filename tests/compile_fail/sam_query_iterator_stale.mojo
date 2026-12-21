from blazeseq import SamReader, SamIndex


def main() raises:
    var reader = SamReader.open_bgzf("reads.sam.bgz")
    var query = reader.query(SamIndex("reads.sam.bgz.csi"), "chr1", 0, 100)
    var it = query.views()
    var bases = it.__next__().sequence()
    _ = it.__next__()
    print(bases)
