# <img src="assets/blazeseq.svg" width="30" alt=""> BlazeSeq

**High-performance bioinformatics I/O for Mojo**

BlazeSeq reads and writes sequencing reads, reference sequences, genomic intervals and annotations. Its Mojo readers share the same operations for borrowing a view, keeping an owned record and reusing a buffer.

[Documentation](https://mosafi2.github.io/BlazeSeq/overview/) · [Mojo API](https://mosafi2.github.io/BlazeSeq/api/) · [Examples](examples/README.md) · [Benchmarks](benchmark/README.md) · [Python bindings](python/README.md)

[![Run Mojo tests](https://github.com/MoSafi2/BlazeSeq/actions/workflows/run-tests.yml/badge.svg?branch=main)](https://github.com/MoSafi2/BlazeSeq/actions/workflows/run-tests.yml)
[![Mojo](https://img.shields.io/badge/Mojo-1.3+-fire)](https://mojolang.org)
[![License](https://img.shields.io/badge/License-MIT-green)](LICENSE)

## Read a FASTQ file

Add BlazeSeq to a Pixi project with the `https://conda.modular.com/max` and `conda-forge` channels and `preview = ["pixi-build"]`.

```bash
pixi add blazeseq --git https://github.com/MoSafi2/BlazeSeq.git
```

Save this as `reads.mojo`. It prints the ID and length of each read from a plain or gzip-compressed file.

<!-- example: checked_fastq.mojo -->
```mojo
"""Print IDs and lengths, propagating errors through the last record."""

from std.sys import argv
from blazeseq import FastqReader


def main() raises:
    var args = argv()
    if len(args) != 2:
        raise Error("Expected one FASTQ path")
    var reader = FastqReader(String(args[1]))
    while case .some(row) = reader.next_view():
        print(row.id(), len(row))
```

```bash
pixi run mojo run reads.mojo reads.fastq.gz
```

`next_view()` borrows from the reader until the next read. It returns `None` at the end of the file and raises on a parsing error. Use [`next_record()`](examples/keep_read.mojo) when you need to keep a read.

## Features

- **Unified reader API** — Use `next_view()`, `next_record()` or `read_into()` across formats. FASTQ also supports [batches](examples/batch_sizes.mojo).
- **High-throughput parsing** — BlazeSeq uses SIMD scanning, reusable buffers and optional parallel gzip decompression.
- **GPU support** — Transfer selected FASTQ fields to a Mojo kernel. The [GC content example](examples/gc_content.mojo) transfers only sequences and read boundaries.

## File formats

| Format | Read and write | Reader capabilities |
| --- | --- | --- |
| [FASTQ](https://mosafi2.github.io/BlazeSeq/formats/#fastq) | Sequencing reads | Paired files, batches and GPU transfers |
| [FASTA](https://mosafi2.github.io/BlazeSeq/formats/#fasta) | Sequences | Stream long sequences in chunks |
| [FAI](https://mosafi2.github.io/BlazeSeq/formats/#fai) | Index entries | Read FASTA and FASTQ indexes |
| [BED](https://mosafi2.github.io/BlazeSeq/formats/#bed) | Genomic intervals | BED3–9, BED12 and extra columns |
| [GFF3](https://mosafi2.github.io/BlazeSeq/formats/#gff3) | Annotations | Query attributes and decode escaped values |
| [GTF](https://mosafi2.github.io/BlazeSeq/formats/#gtf) | Annotations | Read quoted and repeated attributes |

Use [`open_writer()`](examples/filter_fastq.mojo) to write to a plain file, gzip stream or memory buffer.

## Contributing and citation

See [CONTRIBUTING.md](CONTRIBUTING.md) for testing and documentation checks. For reproducible work, cite [BlazeSeq](https://github.com/MoSafi2/BlazeSeq) with the release tag or exact commit, compiler version and configuration used.

BlazeSeq grew out of [MojoFastTrim](https://github.com/MoSafi2/BlazeSeq/tree/MojoFastTrim). The parsing approach was inspired by [needletail](https://github.com/onecodex/needletail). The test corpus draws on BioJava, Biopython and BioPerl.

[MIT license](LICENSE)
