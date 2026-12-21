from blazeseq import SamReader, SamIndex


def main() raises:
    var reader = SamReader.open_bgzf("reads.sam.bgz")
    var query = reader.query(SamIndex("reads.sam.bgz.csi"), "chr1", 0, 100)
    var bases = query.next_view().value().sequence()
    _ = query.next_view()
    print(bases)
