# Separate SAM and BAM records

SAM and BAM have independent records and views. They share the `Alignment` trait for algorithms that work across formats.

## Storage decision

We chose a hybrid after prototyping both layouts in Mojo.

- [SAM](../blazeseq/sam/record.mojo) keeps the line, parsed numbers, CIGAR statistics and field boundaries. The scanner already computes those values, so repeated access needs no decimal parsing or conversion to binary.
- [BAM](../blazeseq/bam/record.mojo) keeps the binary body and field boundaries. Fixed-width fields are read at their native offsets. Views borrow the header dictionary. Owners copy just the referenced names into the same allocation as the body.
- [DecodedAlignment](../blazeseq/alignment/decoded.mojo) remains available for algorithms that need decoded fields. Decoded reads validate before query filtering. Ordinary reads skip the temporary decode layout.

## Types

| Reader | Borrowed until advancement | Owned independently |
| --- | --- | --- |
| `SamReader` | `SamView` | `SamRecord` |
| `BamReader` | `BamView` | `BamRecord` |

## Migration

For a borrowed view, replace `AlignmentRecord(row)` with `row.to_record()`. For a retained record, copy it with `SamRecord(record)` or `BamRecord(record)`. Use the concrete types above for annotations and constructors. Keep `[A: Alignment]` for algorithms that work across formats.

The reader API is unchanged. Use `reader.Record()` to create the matching record type in generic code. The compiler rejects stale borrows and records passed to the wrong reader.

## How other readers store a record

| Library | SAM input | BAM input |
| --- | --- | --- |
| noodles | [SAM Fields](https://github.com/zaeleus/noodles/blob/a1012653c72767e05a8b9afca6dd2f4f6f907ccb/noodles-sam/src/record/fields.rs) keeps field bytes and boundaries. Accessors parse numbers on demand. | [BAM Record](https://github.com/zaeleus/noodles/blob/a1012653c72767e05a8b9afca6dd2f4f6f907ccb/noodles-bam/src/record.rs) owns bytes and a length. Its borrowed RecordRef reads fixed offsets. |
| HTSlib 1.25 | [sam_parse1](https://github.com/samtools/htslib/blob/1.25/sam.c#L2668) converts the text into the same representation as BAM. | [bam1_t](https://github.com/samtools/htslib/blob/1.25/htslib/sam.h#L214-L260) stores typed core fields and a single packed buffer for variable data. |

Both noodles records implement a common alignment trait. Its separate [RecordBuf](https://github.com/zaeleus/noodles/blob/a1012653c72767e05a8b9afca6dd2f4f6f907ccb/noodles-sam/src/alignment/record_buf.rs) holds decoded fields for either format.

## Prototypes

The out-of-tree prototypes compared these layouts with the previous reader on identical inputs.

| Input | noodles style | HTSlib style |
| --- | --- | --- |
| BAM | Keep the binary body and read the first 32 bytes at fixed offsets. | Unpack the core once and keep the variable fields packed. |
| SAM | Keep text and boundaries. Parse numbers on access. | Parse the core and pack the variable fields during the read. |

The [SAM scanner](../blazeseq/sam/scan.mojo) supplied the third option for SAM. Keeping the original line and parsed numbers avoids both repeated decimal parsing and repacking every variable field.
