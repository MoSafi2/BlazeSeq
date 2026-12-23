from blazeseq import DelimitedReader, DelimitedRecord, MemoryReader


def main() raises:
    var r = DelimitedReader(MemoryReader("a\nb\n"))
    var rec = DelimitedRecord()
    _ = r.read_into(rec)
    var s = rec.get_span(0)
    _ = r.read_into(rec)
    print(s[0])
