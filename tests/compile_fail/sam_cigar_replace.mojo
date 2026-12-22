from blazeseq.alignment import SAM
from blazeseq import SamReader, MemoryReader, AlignmentRecord


def main() raises:
    var r = SamReader(
        MemoryReader("r\t4\t*\t0\t0\t1M\t*\t0\t0\tA\t!\tXY:B:s,1\n")
    )
    var record = AlignmentRecord[SAM]()
    _ = r.read_into(record)
    var values = record.cigar()
    _ = r.read_into(record)
    print(values)
