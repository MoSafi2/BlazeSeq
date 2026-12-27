from blazeseq import BamReader


def main() raises:
    var reader = BamReader("reads.bam")
    var stream = reader.batches()
    print(stream.header().reference_count())
