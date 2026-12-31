from blazeseq import Gff3Reader, BytesIO


def main() raises:
    var reader = Gff3Reader(BytesIO("a\t.\tx\t1\t1\t.\t+\t.\tID=x\n"))
    var row = reader.next_view().value().attributes()
    _ = reader.next_view()
    print(row.get("ID").value().to_string())
