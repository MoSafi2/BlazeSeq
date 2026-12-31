"""Run with pixi run mojo run -I . examples/checked_readers.mojo."""
from blazeseq import (
    BedReader,
    FaiReader,
    FastaReader,
    BytesIO,
    Gff3Reader,
    GtfReader,
    GtfRecord,
    DelimitedReader,
)


def main() raises:
    var table = DelimitedReader(
        BytesIO("name,value\na,1\n"), delimiter=44, has_header=True
    )
    while case .some(row) = table.next_record():
        print(row[0], row[1])

    var bed = BedReader[6, BytesIO](
        BytesIO("chr1\t1\t8\tname\t30\t+\tcustom\n")
    )
    while case .some(row) = bed.next_view():
        row.validate()
        print(
            row.chrom(),
            row.chrom_start(),
            row.chrom_end(),
            len(row.extra(0).value()),
        )

    var index = FaiReader(BytesIO("chr1\t4\t6\t4\t5\n"))
    var entries = index.collect()
    for entry in entries:
        print(entry.name(), entry.length())

    var gff = Gff3Reader(
        BytesIO("chr1\ts\tgene\t1\t8\t.\t+\t.\tID=g1;Name=X\n")
    )
    while case .some(row) = gff.next_view():
        if case .some(id) = row.attributes().get("ID"):
            print(id)
        row.validate()

    var gtf = GtfReader(
        BytesIO('chr1\ts\tgene\t1\t8\t.\t+\t.\tgene_id "g1";\n')
    )
    var record = GtfRecord()
    while gtf.read_into(record):
        print(record.Attributes.gene_id)

    var fasta = FastaReader(BytesIO(">chr1\nAC\nGT\n>skip\nNN\n"))
    while case .some(header) = fasta.next_header():
        if header == "skip":
            fasta.skip_sequence()
            continue
        print(header)
        var length = 0
        while case .some(chunk) = fasta.next_chunk():
            length += len(chunk)
        print(length)
