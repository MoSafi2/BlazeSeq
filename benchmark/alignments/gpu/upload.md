# Bounded BAM uploads

The public `BamReader.device_batches(ctx)` adapter delivered one million encoded records in **38.07 ms** with 16 workers and reusable device buffers. The previous per-batch synchronized transfer took **109.29 ms**. Both use the same CPU BAM parser and checked BGZF decompression. No nvCOMP or application kernel is required.

## File to device

Warm filesystem cache on an RTX 4070 and i7-13700K, Mojo 1.3.0. Median milliseconds, one warmup and five timed trials in rotating order. All paths include opening the input, reading the header, decompressing and framing the records. GPU paths include buffer allocation, packing and completed upload of native records and Int64 offsets. Each trial ends with context synchronization. Device context creation, round-trip verification, field-level validation, application kernels and output are excluded. [Raw measurements](results/upload/) include 275 timed passes.

| Workers | CPU only | Previous transfer | Wait each batch | Async owned | Async reuse | Previous / reuse |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 268.22 | 370.94 | 305.76 | 291.05 | 290.84 | 1.28× |
| 4 | 89.59 | 112.58 | 100.59 | 91.24 | 89.66 | 1.26× |
| 8 | 42.20 | 111.34 | 55.72 | 43.96 | 43.86 | 2.54× |
| 16 | 22.18 | 109.29 | 52.57 | 38.39 | 38.07 | 2.87× |

The real fixture contains 363,300,486 encoded record bytes excluding the header. At 16 workers the five reuse trials ranged from 37.52 to 38.65 ms. The CPU-only column ends with host batches. Use it to estimate the cost of making data available to a GPU. It does less work than the other four paths.

- Mode 0 counts records and encoded bytes from ordinary `BamReader.batches()`.
- Mode 1 uses the existing `StagedBamBatch(batch, ctx).to_device(ctx)` approach for each of 5,581 host batches.
- Mode 2 combines host batches, reuses buffers and forces synchronization after each of 23 uploads.
- Mode 3 calls `next_batch()` for independent device allocations.
- Mode 4 uses `next_batch()` once and then `read_into(dst)` on the same stream.

The reduction from 109.29 to 52.57 ms combines fewer submissions, fewer allocations and changed synchronization. Removing the per-upload barrier provided a further 1.38× speedup. Owned and reused buffers were close at 16 workers.

## Pinned memory sweep

16 workers, same real fixture. The pinned budget is shared between two slots and includes both columns. The row cap was 65,536. Independent sweeps are subject to run-to-run noise.

| Total MiB | Uploads | Wait each ms | Owned ms | Reuse ms |
|---|---:|---:|---:|---:|
| 2 | 424 | 54.27 | 44.09 | 43.23 |
| 8 | 99 | 51.30 | 39.55 | 41.17 |
| 16 | 47 | 51.64 | 39.09 | 38.72 |
| 32 | 23 | 52.57 | 38.39 | 38.07 |

## Synthetic input

100,000 records, 39,688,890 encoded bytes, 610 original host batches, three device batches at the default 32 MiB budget.

| Workers | CPU only | Previous transfer | Wait each batch | Async owned | Async reuse |
|---|---:|---:|---:|---:|---:|
| 1 | 10.91 | 22.15 | 14.94 | 13.53 | 13.56 |
| 4 | 5.15 | 11.75 | 6.73 | 5.61 | 5.72 |
| 8 | 2.60 | 11.68 | 5.41 | 4.14 | 4.07 |
| 16 | 2.11 | 12.45 | 6.27 | 4.98 | 4.79 |

## Reproduce

Use the project Pixi environment with GPU access. Set DATA to the folder containing synthetic.bam. Pass the same local million-record BAM used in the other experiments. Omit that argument for synthetic only.

```bash
bash benchmark/alignments/gpu/run_upload.sh path/to/hg.bam
python benchmark/alignments/gpu/report_upload.py
```

The second command summarizes the checked-in trials. The runner reports its own results in OUT (default .pixi/alignment-gpu/upload-run). Before timing each worker and budget combination it downloads the reused batches, checks every length word and offset, and compares each body in order with the ordinary reader. Every timed pass checks byte and record totals. See the [GPU tests](../../../tests/gpu/test_bam_batch.mojo) for retention, retry, queued consumers, partial transfers and error propagation.
