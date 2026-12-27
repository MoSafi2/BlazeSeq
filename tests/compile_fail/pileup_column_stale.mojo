from blazeseq import BamReader


def main() raises:
    var r = BamReader("reads.bam")
    var pileup = r^.pileup()
    var column = pileup.next_column().value()
    _ = pileup.next_column()
    for entry in column:
        print(entry.record().qname())
