from blazeseq import BamReader


def main() raises:
    var r = BamReader("reads.bam")
    var pileup = r^.pileup()
    var column = pileup.next_column().value()
    var entries = column.__iter__()
    var entry = entries.__next__()
    _ = pileup.next_column()
    print(entry.record().qname())
