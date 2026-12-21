---
title: Getting started
description: Add BlazeSeq to a Pixi project, compute FASTQ statistics in Mojo and choose how to read your data.
---

BlazeSeq is a high-performance bioinformatics I/O library for Mojo. Its readers share an API for [sequence files, intervals and annotations](../formats/). You can inspect a borrowed view, keep an owned record or reuse storage across reads. FASTQ also supports batches and GPU transfers.

## Quick start

Add BlazeSeq from GitHub to your Mojo project. Your Pixi workspace needs the `https://conda.modular.com/max` and `conda-forge` channels and `preview = ["pixi-build"]`.

```bash
pixi add blazeseq --git https://github.com/MoSafi2/BlazeSeq.git --rev DOCS_REVISION
```

### Count reads and bases

Download [reads.fastq](../reads.fastq) and save this program as `stats.mojo` in the same directory.

```example
fastq_stats.mojo
```

Run it from your project directory.

```bash
pixi run mojo run stats.mojo reads.fastq
```

### Check the result

```text
Reads: 3
Bases: 75
Mean length (bp): 25.0
```

Each of the three reads has 25 bases. The loop borrows one read at a time and keeps only the two counters. It prints the totals after reaching the end of the file. A truncated read raises an error before any totals are printed.

To process your own data, replace `reads.fastq` with a plain or gzip-compressed FASTQ file.

See [Reading and writing](../reading/) to filter reads into a new file, or [Batches and GPU](../device-batches/) to process several reads at once.
