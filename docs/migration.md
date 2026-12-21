# Migrating to checked readers

| Previous pattern | Current approach |
| --- | --- |
| Bare single-reader iteration | Choose `views()` or `records()` for diagnostic loops. |
| `read_view()`, manual `__next__()` or EOF exceptions | Loop over `next_view()` or `next_record()` until `None`. |
| FASTQ `has_more()` | Read the next optional result directly. |
| Fixed input growth flag | Set equal `capacity` and `max_capacity` for a fixed buffer. |
| Implicit BED column interpretation | Specify the standard width such as `BedReader[6]`. |
| `MemoryWriter` or `GZWriter` | Use [open_writer](https://mosafi2.github.io/BlazeSeq/reading/#write-filtered-fastq) and check scope exit. |
| Python `parser` or `create_parser` | Call `blazeseq.reader(path)`. |

For a conversion that must process every row, use [checked reads](https://mosafi2.github.io/BlazeSeq/reading/#propagate-errors). Only FASTQ supports batches. See the [release history](https://github.com/MoSafi2/BlazeSeq/blob/main/CHANGELOG.md) for other changes.

## Earlier parser names

| Previous type | Import from `blazeseq` |
| --- | --- |
| FastqParser | FastqReader |
| FastaParser | FastaReader |
| FaiParser | FaiReader |
| BedParser | BedReader |
| Gff3Parser | Gff3Reader |
| GtfParser | GtfReader |

Import these types from `blazeseq`. Format modules end in `.reader`. Replace `ParserConfig` with compile-time validation flags and runtime buffer limits.
