from blazeseq.alignment import SAM
from blazeseq import SamReader, MemoryReader, AlignmentRecord


def main() raises:
    var r = SamReader(MemoryReader("r\t4\t*\t0\t0\t*\t*\t0\t0\tA\t!\n"))
    var record = AlignmentRecord[SAM]()
    _ = r.read_into(record)
    var seq = record.sequence()
    _ = r.read_into(record)
    print(seq)
