from blazeseq import SamReader, DecodedAlignment


def main() raises:
    var reader = SamReader("reads.sam")
    var row = DecodedAlignment()
    _ = reader.read_into(row)
    var text = row.tag("ZZ").value().as_string()
    row.replace(reader.next_view().value())
    print(text)
