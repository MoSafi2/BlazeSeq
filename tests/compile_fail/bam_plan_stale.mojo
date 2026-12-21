from blazeseq import BamReader, BamIndex, BamRegion


def main() raises:
    var reader = BamReader("reads.bam")
    var index = BamIndex.discover("reads.bam")
    var plan = index.plan(reader.header(), BamRegion("chr1", 0, 100))
    var hits = reader.execute(plan)
    plan = index.plan_unmapped()
    _ = hits.next_view()
