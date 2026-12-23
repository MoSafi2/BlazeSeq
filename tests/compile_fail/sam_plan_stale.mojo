from blazeseq import SamReader, Index, Region


def main() raises:
    var reader = SamReader.open_bgzf("reads.sam.bgz")
    var index = Index.discover("reads.sam.bgz")
    var plan = index.plan(reader.header(), Region("chr1", 0, 100))
    var hits = reader.execute(plan)
    plan = index.plan_unmapped()
    _ = hits.next_view()
