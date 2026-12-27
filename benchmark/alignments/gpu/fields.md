# Device-native BAM fields

On the million-record input, scanning packed bases and looking up NM benefited most from GPU execution. The CPU finished filtering and CIGAR counting before the GPU path could finish staging the input. For those two operations, use the CPU when starting from a file unless a later kernel also needs the records on device.

## Measurements

Median milliseconds on an i7-13700K and RTX 4070, Mojo 1.3.0. Each cell gives CPU / GPU. Speedup divides the fastest CPU file median by the fastest GPU file median across the worker sweep. Values below 1 favor CPU.

### HG, 1,000,000 records

| Work | Resident | File 1 worker | File 4 | File 8 | File 16 | File speedup |
|---|---:|---:|---:|---:|---:|---:|
| Flags and MAPQ | 21.471 / 0.411 | 277.50 / 291.36 | 89.78 / 91.41 | 43.04 / 45.43 | 23.09 / 38.42 | 0.60× |
| GC count | 66.774 / 1.237 | 337.32 / 291.29 | 92.36 / 90.97 | 77.70 / 45.58 | 77.11 / 39.03 | 1.98× |
| Aligned bases | 27.379 / 0.644 | 284.82 / 291.28 | 91.29 / 90.94 | 46.72 / 49.49 | 28.37 / 38.79 | 0.73× |
| Quality sum | 43.059 / 3.625 | 308.12 / 291.28 | 90.10 / 90.14 | 47.79 / 43.61 | 46.81 / 38.42 | 1.22× |
| NM lookup | 59.495 / 3.296 | 329.99 / 291.36 | 90.85 / 93.41 | 71.05 / 45.37 | 70.22 / 38.87 | 1.81× |

### Synthetic, 100,000 records

| Work | Resident | File 1 worker | File 4 | File 8 | File 16 | File speedup |
|---|---:|---:|---:|---:|---:|---:|
| Flags and MAPQ | 1.840 / 0.020 | 12.13 / 14.14 | 5.63 / 6.02 | 2.92 / 4.19 | 3.50 / 5.43 | 0.70× |
| GC count | 10.087 / 0.223 | 21.57 / 13.70 | 11.92 / 5.56 | 11.82 / 4.31 | 12.52 / 5.11 | 2.74× |
| Aligned bases | 1.305 / 0.028 | 12.39 / 13.56 | 5.07 / 5.56 | 3.04 / 4.20 | 3.69 / 4.91 | 0.72× |
| Quality sum | 5.201 / 0.450 | 16.54 / 13.81 | 7.04 / 6.01 | 7.12 / 4.43 | 7.85 / 5.12 | 1.59× |
| NM lookup | 7.044 / 0.286 | 18.91 / 13.67 | 9.43 / 5.88 | 9.41 / 4.28 | 10.23 / 5.00 | 2.20× |

## What the timers include

- **Resident** measures a single CPU loop over retained AlignmentBatch rows or one GPU thread per row over retained DeviceBamBatch buffers. Both write an ordered result array. GPU time includes kernel launches and final synchronization. Upload and download are outside this timer.
- **File** starts at reader construction with a warm filesystem cache. Both paths use CPU BGZF decoding and framing. Workers control BGZF parallelism. The current CPU baseline has one field consumer calling `next_view()`. The GPU path includes bounded `device_batches(ctx)` staging, `read_into` reuse, kernels, copying all results to pinned host memory and synchronization. Both reuse output storage. Context creation, compilation, result comparison and file output are excluded.
- Each configuration has one warmup and five timed trials. File trials alternate CPU/GPU order. Every pass checks every ordered UInt64 result against the one-worker CPU reader outside the timer. The harness keeps full resident copies and output arrays for comparison, so choose an input that fits in memory. The [streaming reader](upload.md) can reuse buffers across larger files.

The [benchmark](bam_fields.mojo) filters with flag mask 0x904 clear and MAPQ 30–254, counts literal C/G bases, sums M, = and X lengths, sums numeric qualities and looks up integer NM. Missing qualities sum to zero. Missing NM maps to zero and present values are shifted by 2³¹ + 1. The device reads native four-bit bases while the CPU uses its existing sequence iterator. These are separate workloads with field-specific checks.

## Reproduce

From the repository root in the project environment, set DATA to the directory containing synthetic.bam. The optional argument supplies the million-record BAM. The runner also checks four small fixtures.

```bash
bash benchmark/alignments/gpu/run_fields.sh path/to/hg.bam
python benchmark/alignments/gpu/report_fields.py
```

The runner reports new results under `.pixi/alignment-gpu/field-run` by default. The second command summarizes the [saved measurements](results/fields/).
