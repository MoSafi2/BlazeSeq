from blazeseq import SamReader, MemoryReader, SamRecord


def main() raises:
    var r = SamReader(MemoryReader("r\t4\t*\t0\t0\t*\t*\t0\t0\tA\t!\n"))
    var record = SamRecord()
    _ = r.read_into(record)
    var row: type_of(record.view()) = record
    _ = r.read_into(record)
    print(row.sequence())
