from blazeseq import BamReader, DecodedAlignment


def main() raises:
    var reader = BamReader("reads.bam")
    var row = DecodedAlignment()
    _ = reader.read_into(row)
    var name = row.tag("NM").value().name()
    _ = reader.read_into(row)
    print(name)
