from blazeseq import BamReader


def main() raises:
    var reader = BamReader("reads.bam")
    var record = reader.Record()
    _ = reader.read_into(record)
    var ops = record.cigar().cursor()
    _ = reader.read_into(record)
    print(Bool(ops.next_op()))
