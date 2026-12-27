from blazeseq import BamReader


def main() raises:
    var stream = BamReader("reads.bam").batches(max_records=1)
    var batch = stream.next_batch()
    var row = batch.value()[0]
    batch = stream.next_batch()
    print(row.sequence()[0])
