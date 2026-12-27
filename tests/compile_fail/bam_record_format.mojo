from blazeseq import BamReader, SamReader


def main() raises:
    var sam = SamReader("reads.sam")
    var bam = BamReader("reads.bam")
    var record = sam.Record()
    _ = sam.read_into(record)
    _ = bam.read_into(record)
