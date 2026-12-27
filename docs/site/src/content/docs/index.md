---
title: BlazeSeq
description: Stream bioinformatics records with Mojo.
---

BlazeSeq reads FASTQ, FASTA, FAI, BED, GFF3, GTF, SAM and BAM. Use a checked writer to send FASTQ records to files, memory or gzip streams.

[GitHub](https://github.com/MoSafi2/BlazeSeq) · [API reference](./api/blazeseq/) · [PyPI](https://pypi.org/project/blazeseq/)

## Quick start

Use Mojo 1.3 or newer and MAX 26.8 or newer. From a checkout, run the supplied example with Pixi.

```bash
pixi install
pixi run mojo run -I . examples/checked_fastq.mojo tests/test_data/fastq_parser/example.fastq
```

The sample contains three reads of 25 bases each. To write them to a new gzip file, run the [streaming writer example](./writing/).

```bash
pixi run mojo run -I . examples/example_fastq_writer.mojo tests/test_data/fastq_parser/example.fastq copy.fastq.gz
```

## Next steps

- [Read FASTQ](./reading/) with borrowed views, owned records, reusable batches or paired inputs. Each FASTQ record must occupy four lines.
- [Read SAM and BAM](./alignments/) with shared alignment views and owned records.
- [Write records](./writing/) with automatic compression, checked completion and custom backends.
- [Stage FASTQ for a GPU](./device-batches/) with bounded pinned storage and optional DNA packing.
- [Browse the source examples](https://github.com/MoSafi2/BlazeSeq/tree/main/examples).

## Migrating to Mojo 1.3

| Previous type | Import from `blazeseq` |
| --- | --- |
| FastqParser | FastqReader |
| FastaParser | FastaReader |
| FaiParser | FaiReader |
| BedParser | BedReader |
| Gff3Parser | Gff3Reader |
| GtfParser | GtfReader |

Format modules now end in `.reader`. The byte-source trait is still `Reader`. Both FASTQ and FASTA drop `ParserConfig`. Use named compile-time flags such as `check_ascii=True`. FASTQ also accepts `check_quality` and `grow`. Pass size limits and the quality schema at runtime.

Use `with open_writer(destination) as writer` in place of the old `buffered_writer_for_*` constructors, `MemoryWriter` and `GZWriter`. Custom backends implement `write_once`. See the [writer guide](./writing/) for memory output, custom backends and error handling.
