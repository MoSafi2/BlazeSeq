from blazeseq import SamReader, BytesIO, SamRecord


def main() raises:
    var r = SamReader(
        BytesIO("r\t4\t*\t0\t0\t1M\t*\t0\t0\tA\t!\tXY:B:s,1\n")
    )
    var record = SamRecord()
    _ = r.read_into(record)
    var values = record.cigar()
    _ = r.read_into(record)
    print(values)
