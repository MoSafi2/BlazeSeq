# Sending intact BAM chunks to the GPU

For cached file input and device output, **8 MiB direct uploads with two streams** took 39.04 ms on the RTX 4070. CPU preparation took 43.59 ms with the original batching and 41.28 ms with matching 8 MiB boundaries. About half the time saved came from batching. For host output the two 8 MiB paths were essentially tied.

## Comparison

Median wall milliseconds for the same [million-record BAM](README.md#reproduce), 108,427,513 compressed bytes, 5,582 nonempty members and 363,323,065 decoded bytes. All columns use nvCOMP to inflate, verify the CRCs and sizes, and pack ordered output. The column label identifies where BGZF headers are parsed and nvCOMP inputs prepared. The original host path fills up to 1,024 nonempty blocks. Other paths stop at the byte limit or 1,024 blocks, whichever comes first.

| Input | Streams | Output | Original CPU | CPU 8 MiB | GPU 8 MiB | GPU 16 MiB | GPU 24 MiB |
|---|---:|---|---:|---:|---:|---:|---:|
| Cached file | 2 | Device | 43.59 | 41.28 | **39.04** | 41.03 | 41.81 |
| Cached file | 2 | Host | 50.76 | **48.06** | 48.11 | 49.32 | 49.88 |
| Cached file | 1 | Device | 59.67 | 64.00 | 59.84 | 58.96 | **57.05** |
| Cached file | 1 | Host | 73.38 | 76.75 | 73.85 | 73.33 | **70.19** |
| Memory | 2 | Device | 36.23 | **35.70** | 36.26 | 38.52 | 37.37 |
| Memory | 2 | Host | 43.92 | **41.24** | 44.96 | 46.80 | 46.09 |

Each group used a warmup and 15 trials with rotating preparation order. GPU 8 MiB beat the original path in 15/15 paired cached-file trials with two streams and device output, and beat the matched control in 13/15. On the 5.4 MB synthetic BAM all paths used a single batch. Direct 8 MiB took 4.00 ms against 3.87 ms for the original path under those conditions. [All 1,200 measurements](results/direct/) include both sources and both output destinations.

## What moved to the device

The [CUDA experiment](inflate.cu) reads file bytes straight into reusable pinned buffers. For memory input it copies the snapshot into pinned buffers. The host transfers intact BGZF members, including headers and trailers. Each compressed byte crosses the host link once. A device-to-device copy carries any unconsumed suffix into the next window, including split headers, trailers and payloads.

A single GPU thread follows the dependent BSIZE chain to avoid interpreting a gzip signature inside compressed data as a header. It records payload offsets, lengths, CRCs, aligned scratch offsets and ordered output positions. A parallel gather kernel aligns the DEFLATE payloads for nvCOMP and builds pointer and size arrays. The host waits for a 16-byte summary per window to submit the exact chunk count. A subsequent window can overlap the preceding decode on the second stream.

On cached file input with two streams and device output, measured host staging fell from 22.24 to 15.34 ms. The direct 8 MiB path spent 4.92 ms on upload and suffix copies, and 4.30 ms on parsing and summary return. The combined upload and setup interval including gather rose from 5.97 to 10.77 ms. Timings overlap, so use wall times for the comparison. The matched CPU control shares the same batch boundaries but still reads through the original 4 MiB cache and repacks on the host. The difference includes both the change in buffering and GPU preparation.

The [trusted-input restrictions](inflate.md#scope-and-correctness) still apply. An untimed CPU preflight validates the entire snapshot. Timed file runs check incoming bytes against it. Warmups compare every decoded byte with the CPU reference. Tests force a split header at the 8 MiB boundary and more than 1,024 members in the following window. The benchmark ends before BAM record parsing. This is host-mediated transfer, with no GPUDirect Storage dependency.

## Reproduce

Use the [same dependencies and synthetic data](inflate.md#run). The optional real BAM is the first argument. The default experiment remains available without COMPARE.

```bash
NVCC=/usr/bin/nvcc COMPARE=1 TRIALS=15 pixi run bash benchmark/alignments/gpu/run_inflate.sh short.bam
python benchmark/alignments/gpu/report_direct.py
```

The runner reports new results under .pixi/alignment-gpu/decode-run/direct. The second command summarizes the checked-in CSVs. Pass a directory to summarize a different run.
