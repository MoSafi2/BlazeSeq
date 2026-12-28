from blazeseq import DecodedAlignmentBatch


def main() raises:
    var batch = DecodedAlignmentBatch()
    var row = batch[0]
    batch.clear()
    print(row.qname())
