from blazeseq import BamReader, Index, Region


def main() raises:
    var reader = BamReader("reads.bam")
    var index = Index.discover("reads.bam")
    var plan = index.plan(reader.header(), Region("chr1", 0, 100))
    var hits = reader.execute(plan)
    plan = index.plan_unmapped()
    _ = hits.next_view()
