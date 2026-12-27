# CPU BGZF inflation and streamed GPU BAM parsing

Use **32 MiB decoded windows** for the next experiment on this host. At 16 workers, file-to-result GC counting took 26.46 ms versus 77.94 ms with BamReader. Filtering remained slightly faster on CPU. The earlier [fully GPU implementation](bam.md) took 41.68 ms for GC using fewer CPU resources.

This benchmark uses the existing BlazeSeq BGZF framer, checked libdeflate wrapper and thread pool in a [new Mojo producer](hybrid.mojo). It bypasses BgzfReader's per-member output lists. The public reader is unchanged. The hybrid needs CUDA and libdeflate and has no nvCOMP or whole-file verification dependency.

## Phases 1 and 2

Median wall milliseconds for the real one-million-record BAM (108,427,513 compressed bytes, 363,323,065 decoded). Each column is a separate pass through the cached file. Source opening, decoder and worker setup, reading, inflation, CRC and size verification, and final synchronization are timed. The first two columns stop after inflation. The next two deliver the decoded bytes to GPU memory without parsing.

| Workers | Ordinary memory | Pinned memory | Pinned and serial upload | Pinned and overlapped upload |
|---:|---:|---:|---:|---:|
| 1 | 270.31 | 268.70 | 284.46 | 269.83 |
| 4 | 90.21 | 90.09 | 105.61 | 90.10 |
| 8 | 45.19 | 42.83 | 59.63 | 46.09 |
| 16 | 23.44 | 23.83 | 39.64 | 26.29 |

The producer computes disjoint output offsets from BGZF sizes, groups up to four compressed members per job and decodes each directly into its destination. It still stages compressed input for workers. Two pinned windows let the CPU inflate the next window while the previous one uploads. On 16 workers, overlap removed 13.35 ms of the 15.81 ms added by serialized transfers. The upload warmup checks round-tripped bytes.

## Phase 3

Each timing includes a complete file read through ordered UInt32 results in host memory. The CPU baseline is the [existing BamReader benchmark](bam_cpu.mojo) rerun on the same machine. The CPU reader uses a single row consumer plus the BGZF pool and, for parallel reads, an additional feeder. The hybrid caller feeds the pool directly, with workers minus one background threads. Increasing the reader worker setting does not parallelize its per-record GC loop.

| Workers | Filter CPU | Filter hybrid | GC CPU | GC hybrid | Aligned bases CPU | Aligned bases hybrid |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 276.96 | 271.07 | 334.13 | 271.36 | 282.00 | 271.16 |
| 4 | 89.39 | 95.50 | 91.62 | 91.80 | 91.43 | 92.43 |
| 8 | 41.74 | 47.94 | 75.88 | 48.35 | 44.42 | 47.45 |
| 16 | 25.49 | 26.58 | 77.94 | 26.46 | 29.37 | 26.88 |

At 16 workers the hybrid achieved 2.95× for GC and 1.09× for aligned bases. Filtering took 4% longer. On the synthetic 100,000-record BAM, the same hybrid configuration took 3.07, 3.19 and 3.12 ms for filtering, GC and aligned bases respectively. See [all raw measurements](results/hybrid/).

### Windowing and limits

The [CUDA consumer](hybrid.cu) reuses the [BAM kernels](bam_kernels.cuh) for dictionary parsing, verified boundary discovery, exact retry and per-row computation. The CPU does not find BAM record boundaries. An incomplete header or record stays on the device. Its bytes are copied into the next device buffer before the next upload. A trailing fragment at EOF fails the run. There is one CUDA stream and at most one outstanding GPU window while the CPU fills the other. The host drains the exact result count before submitting the next window.

The two 32 MiB host input windows use 64 MiB of pinned memory. Two device buffers each reserve a window plus up to one window of carry and a padding byte, about 128 MiB together, plus index arrays and CUB scratch. Input staging and device allocations are independent of file size. The benchmark retains the CPU oracle and final result vectors on the host for comparison. Headers or partial records requiring more than one full window of carry are rejected. The same [inline CIGAR and validation limits](bam.md#how-framing-works) apply.

The real file used 11 decoded windows. A separate 16-worker sweep produced the following medians. These window sizes refer to decoded bytes, unlike the original 8 MiB compressed uploads. More windows introduce more points where all active jobs must complete before submission. Scheduling variability was particularly visible at 8 MiB.

| Window | Filter ms | GC ms | Aligned bases ms |
|---|---:|---:|---:|
| 8 MiB | 56.48 | 60.02 | 56.10 |
| 16 MiB | 32.98 | 32.12 | 31.37 |
| 32 MiB | 27.92 | 27.01 | 26.59 |

## Measurement and reproduction

Seven trials after warmup per case with rotated worker and mode order. RTX 4070, Core i7-13700K, Linux, CUDA 12.4, GCC 13 and Mojo 1.3. GPU setup and allocation are reused and excluded from wall time. One-time setup was 108.73 ms for the real input. Reference loading and output comparison are outside timing. The output comparison checks every row on every pass for all three workloads. The measured inputs had no split records at these boundaries. [Dedicated tests](test_hybrid.py) force split headers, record lengths, bodies, false anchors, bad CRCs and truncation. Compute Sanitizer memcheck reported zero errors on the synthetic hybrid run.

In the hybrid CSV, modes 0–3 correspond to the four columns in phases 1–2. Modes 4–6 are filter, GC and aligned bases. The producer counter measures time inside window filling and worker waits. Setup is repeated as metadata on each row. CPU task IDs 0–2 use the same workload order.

From the repository root with the [local datasets](README.md#reproduce) and libdeflate.so.0 available, run the following. Omit the real BAM argument for synthetic-only testing.

```bash
pixi run alignment-data --records 100000 --rich
NVCC=/usr/bin/nvcc SWEEP=1 pixi run bash benchmark/alignments/gpu/run_hybrid.sh short.bam
python benchmark/alignments/gpu/report_hybrid.py
```

The runner writes new results under .pixi/alignment-gpu/hybrid-run. Override OUT, TRIALS, WINDOW_KIB, ARCH or CXX as needed. The standalone report defaults to the included data and accepts a result directory.
