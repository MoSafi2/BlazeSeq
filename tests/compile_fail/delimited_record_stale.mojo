from blazeseq import DelimitedReader, DelimitedRecord, BytesIO


def main() raises:
    var r = DelimitedReader(BytesIO("a\nb\n"))
    var rec = DelimitedRecord()
    _ = r.read_into(rec)
    var s = rec.get_span(0)
    _ = r.read_into(rec)
    print(s[0])
