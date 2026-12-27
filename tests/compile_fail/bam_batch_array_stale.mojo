from blazeseq import BamReader


def main() raises:
    var stream = BamReader("reads.bam").batches[decoded=True](max_records=1)
    var batch = stream.next_batch()
    var values = batch.value()[0].tag("XY").value().as_array[DType.int16]()
    batch = stream.next_batch()
    print(values[0])
