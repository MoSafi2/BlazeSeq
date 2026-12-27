# GPU BGZF compression with nvCOMP

The [GPU-resident follow-up](resident.md) removes the host round trip and measures a faster end-to-end path.

**Keep the CPU writer for this workload.** On the RTX 4070 and i7-13700K, the 16-worker libdeflate writer produced a smaller file and finished the indexed write about 39 ms sooner than either GPU configuration. These results cover a host-fed writer. GPU-resident record assembly might change the balance.

## End-to-end result

The [coordinate sort](sort.md) reads one million shuffled records, sorts on GPU, downloads records and offsets, then validates and writes BAM plus BAI. Only the writer configuration changes. The same 16-worker input pipeline and GPU sort run in every case. Median milliseconds from [five fresh processes per setting](results/encode/indexed.csv) after one warmup, rotating the order each round. File close is included, with no forced storage flush.

| Writer | Checked write + index ms | Entire command ms | BAM MB |
|---|---:|---:|---:|
| libdeflate level 1, 16 workers | 304.38 | 653.62 | 112.31 |
| nvCOMP algorithm 1, 512 blocks | 343.83 | 696.13 | 125.25 |
| nvCOMP algorithm 2, 512 blocks | 343.53 | 691.92 | 113.61 |

The write stage includes writer initialization, record access in sorted order, validation, serialization, BGZF compression, file writes and BAI generation. All three use the existing alignment writer and its index builder. Algorithm 1 increased file size by 11.5%. Algorithm 2 came within 1.2% of libdeflate level 1. Algorithm numbers are independent of CPU compression levels.

## BGZF only

Input is the same 363,323,065 decoded bytes in a contiguous host buffer. The stream timer starts after opening the file and initializing the encoder. It covers feeding the writer through close, including transfers, framing, checksums and I/O. The total starts before opening and includes encoder setup. Both exclude reading the source and process startup. Each configuration runs once to warm up then five times in one process. A new encoder is constructed each time. [Raw measurements](results/encode/encode.csv).

| Encoder | Stream ms | With setup ms |
|---|---:|---:|
| CPU 1 worker | 1096.01 | 1114.99 |
| CPU 4 workers | 355.87 | 381.63 |
| CPU 8 workers | 187.40 | 193.00 |
| CPU 16 workers | 130.98 | 149.63 |
| GPU algorithm 1, 64 blocks | 416.08 | 449.15 |
| GPU algorithm 1, 256 blocks | 167.89 | 195.15 |
| GPU algorithm 1, 512 blocks | 125.20 | 163.06 |
| GPU algorithm 1, 1024 blocks | 140.64 | 186.45 |
| GPU algorithm 2, 512 blocks | 164.72 | 197.20 |

The fastest GPU stream median falls inside the CPU 16-worker range (102–156 ms). With setup included the CPU median wins. Treat the small stream difference as inconclusive. The two tables measure different workloads and cannot be subtracted to estimate validation overhead.

## Implementation and checks

[Mojo encoder](gpu_bgzf.mojo) stages 65,280-byte blocks into two pinned input slots. The CPU can fill one while [CUDA](deflate.cu) processes the other. One stream computes CRC32 and raw DEFLATE using nvCOMP 6.1, checks per-block status, computes offsets, packs BGZF headers and trailers and returns the compressed bytes. A final stored DEFLATE block caps expansion for incompressible data. The encoder reports compressed member starts for BAI virtual offsets and writes one canonical EOF marker.

The build creates a temporary copy of the alignment writer with the encoder import replaced. The public library and its dependencies are unchanged. Within the GPU benchmark only, the worker argument encodes groups of 16 blocks and the level selects the nvCOMP algorithm.

Independent zlib decoding checked member boundaries, CRC, size, EOF and exact bytes of the last file for each configuration. The indexed outputs passed samtools quickcheck and returned identical counts of 370, 4,364, 49,206 and 1,000,000 for the four queries below. Tests cover empty input, a single byte, partial and exact blocks, filled batches, multiple batches and stored blocks. Compute Sanitizer memcheck reported zero errors for the million-record BGZF run with 512 blocks and algorithm 1.

## Reproduce

From the repository root in the project Pixi environment, with CUDA, g++-13, Mojo 1.3 and samtools available, use the same local coordinate-sorted input as the sort experiment. Its single-run size and header constraints apply.

```bash
uv pip install --target .pixi/alignment-gpu/nv --no-deps nvidia-libnvcomp-cu12==6.1.0.15
bash benchmark/alignments/gpu/run_encode.sh path/to/hg.bam \
    11:60010-70000 11:1000000-1100000 11:5000000-6000000 11
python -B benchmark/alignments/gpu/benchmark_encode.py benchmark/alignments/gpu/results/encode
```

Set NVCOMP_ROOT for an existing installation, SAMTOOLS for its executable, TRIALS for repetitions or OUT for a separate results directory. The script retains inputs and BAM outputs locally under OUT. The default is .pixi/alignment-gpu/encode-run.
