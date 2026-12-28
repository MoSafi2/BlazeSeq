from blazeseq import SamReader, SamBatch


def main() raises:
    var stream = SamReader("reads.sam").batches()
    var batch = SamBatch()
    _ = stream.read_into(batch)
    var row = batch[0]
    _ = stream.read_into(batch)
    print(row.qname())
