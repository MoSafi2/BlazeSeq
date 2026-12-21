---
title: File formats
description: Compare BlazeSeq readers, supported output and format limits, then run a short example for each format.
---

| Format | Reader | Writes | Important limit |
| --- | --- | --- | --- |
| [FASTQ](#fastq) | [FastqReader](../api/blazeseq/fastq/reader/fastqreader/) | Reads and batches | A complete read must fit in `max_capacity`. |
| [FASTA](#fasta) | [FastaReader](../api/blazeseq/fasta/reader/fastareader/) | Sequences | Use chunks for sequences larger than the buffer. |
| [FAI](#fai) | [FaiReader](../api/blazeseq/fai/reader/faireader/) | Index entries | The reader does not seek the indexed file. |
| [BED](#bed) | [BedReader](../api/blazeseq/bed/reader/bedreader/) | Intervals | Choose BED3–9 or BED12 at compile time. |
| [GFF3](#gff3) | [Gff3Reader](../api/blazeseq/gff/reader/gff3reader/) | Features | Supply document directives separately. |
| [GTF](#gtf) | [GtfReader](../api/blazeseq/gtf/reader/gtfreader/) | Features | Strict mode requires gene and transcript IDs on every row. |

These excerpts use in-memory input. Download [checked_readers.mojo](../checked_readers.mojo) and run `pixi run mojo run checked_readers.mojo` in your [Pixi project](../overview/). To read a file, replace the `MemoryReader(...)` argument with a path and omit the `MemoryReader` type parameter.

## FASTQ

The sequence and quality strings must have equal lengths. This read has four bases, so the loop prints `r1 4`.

```example
checked_readers.mojo#fastq
```

For paired files, use [PairedFastqReader](../api/blazeseq/fastq/paired/pairedfastqreader/) and read to the end to detect unequal counts. Zipping two readers stops at the shorter file.

## FASTA

The first sequence spans two lines. Counting chunks prints `chr1` and then `4` without assembling the sequence. Consume all chunks or call `skip_sequence()` before requesting another header.

```example
checked_readers.mojo#fasta
```

## FAI

Each entry gives a name, sequence length, byte offset, bases per line and bytes per line. A sixth field holds the quality offset for FASTQ. Here the newline adds one byte per line. The example prints `chr1 4`.

```example
checked_readers.mojo#index
```

## BED

BED coordinates start at zero and exclude the end. The interval spans seven bases. The last number in `chr1 1 8 6` is the byte length of `custom`, the first field beyond the six standard columns.

```example
checked_readers.mojo#bed
```

## GFF3

Coordinates are one-based and inclusive. The first matching `ID` prints as `g1`. A lookup can stop before a malformed attribute, so the example also validates the full row. Feature reading stops at `##FASTA`.

```example
checked_readers.mojo#gff
```

## GTF

GTF also uses one-based inclusive coordinates. The default profile accepts this gene without a transcript ID. The loop prints `g1` before the next successful read replaces the record contents.

```example
checked_readers.mojo#gtf
```
