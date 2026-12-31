# GFF3 and GTF features

Both readers expose nine columns. The last column determines how to look up
an identifier. A GFF3 gene might carry `ID=g1;Name=X`. A GTF gene typically
uses `gene_id "g1";`. Choose the parser for the input syntax before looking
up the key.

## Retrieve the same gene from both formats

```mojo
from blazeseq import Gff3Reader, GtfReader, MemoryReader

def main() raises:
    var gff = Gff3Reader(MemoryReader(
        "##gff-version 3\nchr1\ts\tgene\t11\t20\t.\t+\t.\tID=g1;Name=X\n"
    ))
    while case .some(row) = gff.next_view():
        row.validate()
        if case .some(identifier) = row.attributes().get("ID"):
            print(identifier, row.start(), row.end())

    var gtf = GtfReader(MemoryReader(
        'chr1\ts\tgene\t11\t20\t.\t+\t.\tgene_id "g1";\n'
    ))
    while case .some(row) = gtf.next_view():
        row.validate()
        if case .some(identifier) = row.attributes().get("gene_id"):
            print(identifier, row.start(), row.end())
```

Both loops print `g1 11 20`. A missing key skips the print. If your analysis
requires that key, raise an error in the `else` branch. A valid row can
lack an application-specific identifier.

## Compare with BED or BAM

Both endpoints are one-based and inclusive. A feature from 11 to 11 covers
one base. Use `row.interval()` to obtain zero-based half-open boundaries,
so the example becomes [10, 20). Use `row.to_region()` to retain the
reference and bounds together. `row.intersects(region)` checks both.
A dot means unstranded. GFF3 also accepts `?` for an unknown strand.

## Read repeated attributes

`get()` stops at the first matching value. It can leave a malformed suffix
unread. To consume all values of a GTF tag, use this loop inside the reader.

```mojo
var tags = row.attributes().get_all("tag")
while case .some(value) = tags.next_value():
    print(value)
```

GTF permits repeated tags, quoted semicolons, escapes and unquoted values.
GFF3 splits a list before decoding percent escapes. For example,
`Parent=a,b%2Cc` has two values, `a` and `b,c`. Use `get_all("Parent")` to
visit them individually. `items().next_item()` on a mutable cursor visits
each key with its decoded field value instead.

For repeated lookups, `row.attributes().to_owned()` checks the entire column
and builds an independent `AttributeIndex`. To keep the whole feature, use
`next_record()` or [reuse a GTF record](../examples/checked_readers.mojo).
Owned records can format a feature line with `write_to(text)`. Preserve
directives separately if you need to reproduce a file header.

## Handle directives and choose validation

GFF3 consumes version and sequence-region directives as metadata.
`sequence_regions()` reports the regions seen so far. `seqid()` returns
the decoded name used by those regions. `raw_seqid()` borrows the input
field. A standalone `##FASTA` or a sequence header ends feature reads.
The reader does not resume annotation parsing after that point.

| Format | Default behavior | Additional checks with `strict=True` |
| --- | --- | --- |
| GFF3 | CDS, including `SO:0000316`, requires phase 0, 1 or 2 | Initial version 3 directive, no repeated version or duplicate sequence-region IDs |
| GTF | A gene can omit its transcript ID | Nonempty gene and transcript IDs even for genes, and a frame on CDS, start codon and stop codon features |

Both strict profiles reject empty required text fields. Neither verifies
a reference genome or follows parent links through a feature graph.

[All formats](README.md) · [BED intervals](bed.md)
