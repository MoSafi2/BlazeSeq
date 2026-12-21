from blazeseq import SamReader, DecodedAlignment


def main() raises:
    var reader = SamReader("reads.sam")
    var row = DecodedAlignment()
    _ = reader.read_into(row)
    var bases = row.sequence()
    row.replace(reader.next_view().value())
    print(bases[0])
