from blazeseq import SamReader, SamIndex, SamRegion


def main() raises:
    var reader = SamReader.open_bgzf("reads.sam.bgz")
    var index = SamIndex.discover("reads.sam.bgz")
    var plan = index.plan(reader.header(), SamRegion("chr1", 0, 100))
    var hits = reader.execute(plan)
    plan = index.plan_unmapped()
    _ = hits.next_view()
