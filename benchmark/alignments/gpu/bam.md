# GPU-native BAM parsing from 8 MiB uploads

On one million real records, repeated GC counting ran **1.82× faster than the best measured CPU configuration**. The existing 16-worker BamReader won filtering and aligned-base counting. CPU verification and GPU initialization made the first GPU read slower than every measured CPU configuration.

## File to ordered host output

Median milliseconds from seven measured passes per workload after warmup. Local cached files, RTX 4070, Core i7-13700K. Each pass opens the file and produces one UInt32 per record in host memory. The GPU timings include file reads, snapshot comparison, all transfers, BGZF parsing, inflation, CRC, BAM framing and field computation. No writer or output file serialization is timed. See [measurements](results/bam/) and [input hashes](README.md#reproduce).

| Input and workload | CPU 1 | CPU 4 | CPU 8 | CPU 16 | GPU |
|---|---:|---:|---:|---:|---:|
| Real, filter | 278.69 | 88.76 | 43.06 | **24.75** | 40.06 |
| Real, GC | 333.83 | 89.48 | 75.76 | 78.24 | **41.68** |
| Real, aligned bases | 281.76 | 90.19 | 43.75 | **26.95** | 40.79 |
| Synthetic, filter | 12.13 | 5.44 | **2.99** | 3.38 | 4.04 |
| Synthetic, GC | 21.54 | 11.93 | 11.99 | 12.91 | **4.11** |
| Synthetic, aligned bases | 12.19 | 5.60 | **2.93** | 3.53 | 4.09 |

The [CPU driver](bam_cpu.mojo) calls the existing BamReader with the indicated workers argument and iterates next_view() on one consumer. For parallel BGZF this setting counts the caller and compute workers, with an additional feeder. The GC loop consumes sequence bases on that one consumer. Extra reader workers do not parallelize that loop. The comparison covers this reader API and these [workloads](bam_workloads.mojo), without a separate parallel CPU GC implementation.

### GPU stage medians for the real file

| Workload | File through decoded bytes | Header and framing | Compute and return |
|---|---:|---:|---:|
| Mapped primary, known MAPQ ≥ 30 | 38.14 | 1.23 | 0.54 |
| Count C and G | 39.61 | 1.25 | 0.85 |
| Sum M, = and X lengths | 39.04 | 1.22 | 0.51 |

Stages use synchronized wall clocks and independent medians. The decode stage accounts for roughly 95% of the repeated-read time. These numbers include 13 upload windows for 108,427,513 compressed bytes. The synthetic set has 100,000 records and fits in one upload.

### First-use cost and scope

The [nvCOMP safety constraint](inflate.md#scope-and-correctness) still requires trusted data. The GPU harness first snapshots and CPU-verifies the whole compressed input. The first real filter took **732.82 ms** including 556.07 ms snapshot and preflight, 130.89 ms setup and 45.85 ms file-to-result. This is a single startup observation. The synthetic first filter took 169.30 ms. The repeated timings amortize those upfront costs. Neither timer includes reading the test oracle or checking its results. The reference supplies no record boundaries to the GPU.

## How framing works

1. The [shared decoder](bgzf_device.cuh) uses the [direct upload path](direct.md) with two streams. It packs decoded blocks in order into a contiguous GPU buffer. No decompressed BAM bytes return to the host during a timed pass.
2. The [CUDA parser](bam_device.cu) reads the BAM magic, skips SAM header text and walks the binary reference dictionary. It probes for plausible record starts in the first 512 bytes of each 8 KiB tile.
3. Independent GPU threads follow block_size from each proposed start to the next, checking variable field bounds through QUAL. The chain must cover every byte from the header end to EOF. A mismatch discards the speculative work and retries sequentially on the GPU. Neither measured input required a retry.
4. Records occupy at least 36 bytes including the size word. Dividing each verified start by 36 gives a unique, ordered slot. CUB compacts those offsets. A thread per record evaluates the requested fields and the host receives the ordered results.

This prototype holds the full decoded file in GPU memory and limits decoded size to 2 GiB minus one byte. It supports nonempty data and inline CIGARs. It rejects the long-CIGAR placeholder for aligned-base counting. It skips SAM text interpretation and does not implement full tag or record validation. It is an experiment for known inputs, outside the public reader.

Every timed run compared all results with the single-worker reader after timing. [Fixture tests](test_bam_device.py) split the header, record length and body across BGZF members, trigger recovery with two apparent records inside an auxiliary array, and reject a truncated record. CUDA Compute Sanitizer memcheck reported zero errors on the synthetic data.

## Reproduce

Use the [decompression dependencies](inflate.md#run) and generate the synthetic pair. Omit the optional local BAM argument to run only synthetic data.

```bash
pixi run alignment-data --records 100000 --rich
NVCC=/usr/bin/nvcc TRIALS=7 pixi run bash benchmark/alignments/gpu/run_bam.sh short.bam
python benchmark/alignments/gpu/report_bam.py
```

The runner writes new CSVs and reference vectors under .pixi/alignment-gpu/bam-run and summarizes them. The standalone report defaults to the included results. Pass a directory to summarize a different run.
