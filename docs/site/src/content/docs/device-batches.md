---
title: Batches and GPU
description: Count FASTQ reads in CPU batches and compute GC content per read with a Mojo GPU kernel.
---

Only FASTQ supports batches. Use `next_batch(2)` to read up to two records at a time. Each batch stores identifiers, sequences and qualities in separate columns.

```example
batch_sizes.mojo
```

With [reads.fastq](../reads.fastq), the program prints the read count and total bases in each batch. The last batch contains one read.

```text
2 50
1 25
```

## Compute GC content per read

On a machine with a Mojo-compatible GPU, download [gc_content.mojo](../gc_content.mojo) and [reads.fastq](../reads.fastq) into your [Pixi project](../overview/).

```bash
pixi run mojo run gc_content.mojo reads.fastq
```

The program prints one GC percentage per read in input order.

```text
52.0
60.0
72.0
```

### How the kernel finds each read

`Seq[Encoding.raw]` transfers sequence bytes and exclusive end offsets. IDs and qualities stay on the host. For the first batch, the offsets are `[25, 50]`. Thread zero processes bytes 0 through 24 and thread one processes bytes 25 through 49. Offsets restart in each batch.

The kernel counts uppercase and lowercase C and G. All bases, including N, contribute to the denominator. The kernel reserves `-1.0` for an empty sequence.

```example
gc_content.mojo
```

The upload, kernel and result copy run on the same stream. The host waits at `ctx.synchronize()` before reading the percentages and advancing to the next batch.
