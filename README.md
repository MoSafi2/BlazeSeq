# <img src="assets/blazeseq.svg" width="30" alt=""> BlazeSeq

**High-performance bioinformatics I/O for Mojo**

Read and write sequence and annotation files with a common API. Borrow a view to inspect a record, keep an owned copy, or reuse storage across reads. The FASTQ reader also returns columnar batches and transfers selected fields to the GPU.

[Documentation](https://mosafi2.github.io/BlazeSeq/overview/) · [Mojo API](https://mosafi2.github.io/BlazeSeq/api/) · [Python](python/README.md)

[![Run Mojo tests](https://github.com/MoSafi2/BlazeSeq/actions/workflows/run-tests.yml/badge.svg?branch=main)](https://github.com/MoSafi2/BlazeSeq/actions/workflows/run-tests.yml)
[![Build and deploy docs](https://github.com/MoSafi2/BlazeSeq/actions/workflows/docs.yml/badge.svg)](https://github.com/MoSafi2/BlazeSeq/actions/workflows/docs.yml)
[![Docs](https://img.shields.io/badge/docs-GitHub_Pages-blue)](https://mosafi2.github.io/BlazeSeq/)
[![Mojo](https://img.shields.io/badge/Mojo-1.3+-fire)](https://mojolang.org)
[![License](https://img.shields.io/badge/License-MIT-green)](LICENSE)

## Getting started

Add BlazeSeq from GitHub to your Mojo project. Your Pixi workspace needs the `https://conda.modular.com/max` and `conda-forge` channels and `preview = ["pixi-build"]`.

```bash
pixi add blazeseq --git https://github.com/MoSafi2/BlazeSeq.git
```

Follow the [quick start](https://mosafi2.github.io/BlazeSeq/overview/#quick-start) to count reads and bases and calculate the mean read length in a FASTQ file.

## Read and write data

- **Sequences** — [FASTQ](https://mosafi2.github.io/BlazeSeq/formats/#fastq) including paired reads, [FASTA](https://mosafi2.github.io/BlazeSeq/formats/#fasta) including long sequences in chunks, and [FAI](https://mosafi2.github.io/BlazeSeq/formats/#fai) index entries.
- **Intervals and annotations** — [BED](https://mosafi2.github.io/BlazeSeq/formats/#bed), [GFF3](https://mosafi2.github.io/BlazeSeq/formats/#gff3) and [GTF](https://mosafi2.github.io/BlazeSeq/formats/#gtf).
- **Output** — [write records](https://mosafi2.github.io/BlazeSeq/reading/#write-filtered-fastq) to plain files, gzip streams or memory.

[Python bindings](python/README.md) support single-file FASTQ reads and batches.

## Examples and performance

Use [checked reads](examples/checked_fastq.mojo) to inspect records, [count reads in batches](examples/batches.mojo) or [transfer sequences to a GPU](examples/device_batches.mojo). See the [example index](examples/README.md) for more workflows.

BlazeSeq uses SIMD scanning, reusable buffers and optional parallel gzip decompression. See the [benchmark suite](benchmark/README.md) for workloads and reproduction instructions.

## Contributing and citation

See [CONTRIBUTING.md](CONTRIBUTING.md) for testing and documentation checks. For reproducible work, cite [BlazeSeq](https://github.com/MoSafi2/BlazeSeq) with the release tag or exact commit, compiler version and configuration used.

BlazeSeq grew out of [MojoFastTrim](https://github.com/MoSafi2/BlazeSeq/tree/MojoFastTrim). The parsing approach was inspired by [needletail](https://github.com/onecodex/needletail). The test corpus draws on BioJava, Biopython and BioPerl.

[MIT license](LICENSE)
