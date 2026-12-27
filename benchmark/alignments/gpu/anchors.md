# Can BGZF blocks guide BAM framing?

**Keep block starts experimental.** The writer's packing policy determines
how useful a block start is. Changing only that policy reversed the result
on identical HiFi records. Even a large reduction in GPU framing time
had little effect on file-to-device time. The [public API sweep](device-framing.md) uses local recovery.

## What can generalize

The [SAM/BAM specification, sections 4.1 and 4.2](https://samtools.github.io/hts-specs/SAMv1.pdf)
defines the BAM byte stream independently of the BGZF members.
A member can start inside a length word, a sequence or a tag.
[HTSlib's bam_write1](https://github.com/samtools/htslib/blob/1.23/sam.c)
calls [bgzf_flush_try](https://github.com/samtools/htslib/blob/1.23/bgzf.c)
before writing a record. This tends to align blocks for records that fit.
A record larger than the block can still span multiple members.
[BlazeSeq's BGZF writer](../../../blazeseq/io/bgzf_writer.mojo) instead
fills the available byte capacity. Tools can also recompress existing
BAM bytes without decoding records.

For a cut uniformly distributed over the decoded record stream, the chance
of landing exactly on a start is the number of records divided by total
record bytes. The chance of a start in the first 512 bytes is approximately
the sum of min(record length, 512) over all records divided by total bytes,
ignoring the final stream edge. Each record contributes that many possible
cut positions before the next start. This predicts about 2.45% for the
HiFi file. Fixed-size cuts can correlate with record lengths, so this is a
model for independent cuts, not a file-format guarantee.

## Implementations

The [driver](bam_anchors.mojo) rotates four paths. All use eight workers
and CPU BGZF decompression. The public path is the current CPU-framed
`device_batches()` with default settings and buffer reuse. Its two slots
share 32 MiB. The three GPU paths share the [direct producer](bam_framing.mojo)
with two 32 MiB decoded windows, plus device carry space. They differ in
where the [kernel](../../../blazeseq/bam/_framing.mojo) looks for candidate starts.

- **Tile** uses the existing 8 KiB grid, probing the first 512 bytes of each tile.
- **Member** uses the same probe starting at each decoded BGZF member
  boundary. Closely spaced hints under 8 KiB apart are coalesced to bound
  storage. The producer already knows the offsets from BGZF sizes.
- **Dense** also inserts probes every 8 KiB between retained block hints.

The first record boundary is known after header removal or carry restoration.
Hint positions include both adjustments. Searches stop at the next hint to
prevent duplicates. A false candidate cannot establish a boundary by itself.
Each chain must reach the next candidate exactly, starting with the known
first record. Any mismatch discards all speculation and triggers the exact
walk. Only the last chain can leave a partial record. The original
[prototype limitations](framing.md#checks-and-limitations) still apply.

## Measurements

RTX 4070, i7-13700K, Mojo 1.3.0. Median milliseconds over eight trials per
path after one warmup, with each path appearing twice in every timing slot.
Timers include file open, allocation, decoding, framing, transfers and final
synchronization. They exclude context initialization and downstream work.
The last three columns use the same GPU producer. Small timing differences
overlap across trials. Comparing the public reader with the prototypes also
changes the producer and pinned memory budget.

| Input | Records | Exact block starts | Public CPU | GPU tile | GPU member | GPU dense |
|---|---:|---:|---:|---:|---:|---:|
| ATAC | 10,000,000 | 30,972/30,972 | 206.66 | 164.45 | 163.11 | 165.22 |
| RNA | 10,000,000 | 172/39,440 | 255.03 | 178.26 | 175.90 | 176.48 |
| PacBio HiFi | 26,297 | 9,478/9,478 | 95.77 | 99.28 | 98.17 | 96.65 |
| Oxford Nanopore | 678,277 | 65,318/65,330 | 783.23 | 812.40 | 813.94 | 814.65 |

The [alignment census](block_alignment.py) excludes empty members and those
containing header bytes. RNA had a true start within the first 512 bytes
of every eligible member despite only 0.44% starting exactly on a record.

### Resident framing

A separate diagnostic replays each decoded window eight times after a warmup.
Values are sums of per-window means in ms, including hint upload, launches,
status download and synchronization. Input upload, CPU hint preparation
and decompression are excluded. This isolates framing costs hidden by overlap.
It is not a decomposition of the wall-clock medians.

| Input | Tile | Member | Dense |
|---|---:|---:|---:|
| ATAC | 5.35 | 18.90 | 5.88 |
| RNA | 5.61 | 19.94 | 6.39 |
| HiFi | 1.25 | 0.42 | 0.84 |
| Nanopore | 8.83 | 7.64 | 7.78 |

ATAC illustrates why perfect alignment is insufficient. One chain per
member gave 30,972 starts instead of 246,451, lengthening the dependent
walks. On HiFi, one chain per aligned member gave 9,478 starts instead
of 1,636. Even there the gain was under 1 ms in a roughly 100 ms pipeline.

## Controlled reblocking

[Repack](reblock.py) the first two million ATAC records and the full HiFi
fixture using the same zlib level 1 compressor. Packed output flushes before
a record would cross 65,280 bytes. Fixed output cuts at 65,280 bytes.
Random output uses independent sizes from 32,768 to 65,280 bytes with seed 67.
The script verifies the decompressed bytes including the header match exactly.
Compression ratios and job scheduling can still change with block size.

| Input | Policy | Start within 512 B | Resident tile / member / dense ms | File public / tile / member / dense ms |
|---|---|---:|---:|---:|
| HiFi | Packed | 9,478/9,478 | 1.50 / 0.55 / 0.81 | 102.10 / 110.35 / 105.67 / 109.66 |
| HiFi | Fixed | 200/8,427 | 1.53 / 3.43 / 1.51 | 105.09 / 107.44 / 108.66 / 106.35 |
| HiFi | Random | 274/11,241 | 1.55 / 3.52 / 1.76 | 105.08 / 111.40 / 112.12 / 108.58 |
| ATAC | Packed | 6,199/6,199 | 1.28 / 4.19 / 1.40 | 43.53 / 39.33 / 38.89 / 37.78 |
| ATAC | Fixed | 6,190/6,190 | 1.55 / 4.06 / 1.22 | 42.77 / 37.50 / 37.19 / 39.45 |
| ATAC | Random | 8,271/8,272 | 1.08 / 3.26 / 1.05 | 43.59 / 40.66 / 39.65 / 39.62 |

No measured layout required exact recovery. Verification downloaded every
GPU variant and compared every encoded record in order to the serial reader
outside the timer. [Adversarial tests](test_anchors.py) exercise a false
record pair exactly at a block start, split length words, empty members,
tiny blocks and empty input. The false pair triggers exact recovery.
The fixed-cut HiFi case passed NVIDIA Compute Sanitizer memcheck.
AMD gfx942 and gfx1100 cross-compiled. Only NVIDIA hardware was timed.

## Reproduce

From the repository root in the project environment, supply the four local
BAMs in order. The [runner](run_anchors.sh) creates private copies for the
controlled test under OUT, which defaults to .pixi/alignment-gpu/anchor-run.
Use an empty output directory. WORKERS and TRIALS default to eight.

```bash
pixi run bash benchmark/alignments/gpu/run_anchors.sh atac-10m.bam rna-10m.bam hifi.bam ontdna.bam
python benchmark/alignments/gpu/report_anchors.py
```

The second command summarizes [saved aggregate measurements](results/anchors/).
Pass the runner output directory to summarize a new run instead.
