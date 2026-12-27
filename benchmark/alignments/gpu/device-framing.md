# BAM device batch framing

`BamReader(path, workers=w).device_batches(ctx, gpu_framing=True)`
enables GPU framing. The default `False` keeps CPU framing.
These measurements predate [direct decompression into pinned memory](pipeline.md). Both modes used the same buffered CPU BGZF implementation.
The [standalone experiment](framing.md) used a different producer that
inflated directly into pinned memory. Its results describe a different pipeline.

## End-to-end results

Median milliseconds from opening a warm-cache BAM to synchronized device
batches, including header handling, decompression, staging, framing and
upload. Ratios divide CPU framing time by GPU framing time at equal
worker counts. Both columns deliver GPU-resident records.

| Workers | ATAC CPU | ATAC GPU | Ratio | HiFi CPU | HiFi GPU | Ratio |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1181.90 | 1174.09 | 1.007× | 649.13 | 650.91 | 0.997× |
| 2 | 992.19 | 996.72 | 0.995× | 602.45 | 601.47 | 1.002× |
| 4 | 335.81 | 339.16 | 0.990× | 202.99 | 203.44 | 0.998× |
| 8 | 205.40 | 181.82 | 1.130× | 94.89 | 98.41 | 0.964× |
| 16 | 204.97 | 182.22 | 1.125× | 59.97 | 57.81 | 1.037× |
| 24 | 277.09 | 213.37 | 1.299× | 57.44 | 61.74 | 0.930× |

The fastest ATAC GPU median was 181.82 ms at eight workers, 1.13× the
throughput of the fastest CPU median at 16 workers. At 24 workers both
paths slowed down. HiFi's best times were within 1% of each other. HiFi
has far fewer length words per byte. These observations support keeping
GPU framing opt-in and measuring a representative workload.

- [Short ATAC](results/device-framing/atac.csv) contains 10,000,000 records
  and 2,018,698,787 encoded bytes.
- [Long PacBio HiFi](results/device-framing/hifi.csv) contains 26,297 records
  and 550,087,763 encoded bytes.
- Intel Core i7-13700K, NVIDIA RTX 4070, Mojo 1.3.0. The device context
  stays open. Each run creates a fresh reader, calls `next_batch()` once
  and reuses the result with `read_into()`. Both modes use the defaults of
  32 MiB total pinned space and 65,536 records per batch.
- The [driver](bam_device_framing.mojo) compares every GPU-framed record
  body in order with the scalar reader at each worker count outside timing.
  It warms up each mode once and alternates their order for five timed
  trials, checking record and byte totals. No downstream kernel is timed.

## How it works

The [adapter](../../../blazeseq/bam/device_reader.mojo) alternates two
pinned windows, enqueuing uploads of disjoint ranges while the host
continues filling the window. It retains a suffix for partial records and
record-count cutoffs. The next window's byte target adapts to a cutoff.
The [kernels](../../../blazeseq/bam/_framing.mojo) verify chains of
record lengths, use [local recovery](recovery.md) for speculative splits
and return three status words. Host synchronization for these words can
also wait for earlier work on the same stream. GPU offset scratch can
require one 64-bit entry per 36 input bytes plus an endpoint.

## Reproduce

From the repository root in the Mojo environment, set ATAC and HIFI to
the input paths. The sweep doubles from one worker through the available
logical cores, including the final count and capped at 64.

```bash
src=benchmark/alignments/gpu
out=$(mktemp -d)
mojo build -I . --Werror "$src/bam_device_framing.mojo" -o "$out/compare"
"$out/compare" "$ATAC" 5 > "$out/atac.csv"
"$out/compare" "$HIFI" 5 > "$out/hifi.csv"
```
