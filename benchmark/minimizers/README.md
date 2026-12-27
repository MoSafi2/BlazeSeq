# FASTQ to compact minimizer sketches

On an RTX 4070 and Core i7-13700K, **count–scan–write was 3.10× faster
than the 16-worker CPU baseline on 150 bp reads and 4.51× faster on
variable-length reads**. These measurements cover uncompressed synthetic
files on tmpfs, from opening each file through the last host-visible sketch.
Storage, data distribution and hardware can change the result.

## Reproduce

Run from the repository root. Allow about 1.3 GB for generated data.
Use a fresh directory on tmpfs to reproduce the storage conditions.

```bash
data=$(mktemp -d)
python3 examples/minimizers_gpu/generate.py "$data" --full
pixi run mojo build --Werror -O3 -I . benchmark/minimizers/main.mojo -o "$data/bench"
"$data/bench" "$data/short.fastq" > "$data/short.txt"
"$data/bench" "$data/long.fastq" > "$data/long.txt"
python3 benchmark/minimizers/report.py "$data/short.txt" "$data/long.txt"
```

To inspect the recorded runs without a GPU, run
`python3 benchmark/minimizers/report.py benchmark/minimizers/results/{short,long}.txt`
in Bash.

## Results

Mojo 1.3.0 (421b1046), NVIDIA driver 580.196.07, Linux x86-64.
Wall time and compute time are separate medians of five runs in ms.
Ranges are the smallest and largest wall times. Throughput uses input bases.

| Reads | Path | Wall ms | Range ms | Compute ms | M bases/s | Peak device buffers MiB |
|---|---|---:|---:|---:|---:|---:|
| 150 bp | CPU single | 3373.05 | 3356.91–3407.45 | 3309.66 | 88.9 | — |
| | CPU 16 workers | 558.63 | 548.97–565.40 | 453.01 | 537.0 | — |
| | GPU count–scan–write | 180.41 | 179.57–181.78 | 21.85 | 1662.9 | 31.3 |
| | GPU extract–scan–gather | 183.30 | 180.26–183.66 | 24.88 | 1636.7 | 61.3 |
| 5–40 kb | CPU single | 3640.92 | 3629.89–3644.84 | 3592.30 | 82.4 | — |
| | CPU 16 workers | 602.82 | 585.36–749.08 | 534.15 | 497.7 | — |
| | GPU count–scan–write | 133.53 | 131.45–135.65 | 25.41 | 2246.7 | 61.0 |
| | GPU extract–scan–gather | 135.53 | 132.23–137.58 | 26.07 | 2213.6 | 119.0 |

The geometric mean speedup over multicore was 3.739× for count–scan–write
and 3.682× for extract–scan–gather. Their ranges overlap. The
[example](../../examples/minimizers_gpu/README.md) uses count–scan–write
for both workloads because it also avoids 30.0 and 57.9 MiB of temporary
storage. It recomputes minimizers after the scan. Gather stores candidates
in per-chunk regions and copies them into compact arrays after the same scan.

## Inputs and verification

The generator samples ACGT uniformly with seed 42. Long lengths use a
separate seed 41, log-normal median 15 kb before truncation and log-space
standard deviation 0.4. Reject lengths outside 5–40 kb and finish the
last read. This models HiFi-inspired length variation only.

| File | Reads | Bases | Verified entries |
|---|---:|---:|---:|
| [Short run](results/short.txt) | 2,000,000 | 300,000,000 | 47,832,279 |
| [Long run](results/long.txt) | 18,636 | 300,004,765 | 54,498,994 |

Before timing, compare both GPU paths and the multicore shards with the
single-thread algorithm, including positions, hashes and per-read counts.
The [CPU tests](../../tests/fastq/test_minimizers.mojo) independently
enumerate each window on small fixtures. The [GPU tests](../../tests/gpu/test_minimizers.mojo)
exercise both strategies, buffer reuse and partial final batches.

## Timing boundaries

- Create the GPU context once. Verify, warm up each path, then rotate the
  starting path each round. File generation, verification, printing and
  GPU context startup are outside the timed runs.
- The single-thread CPU streams views. Multicore stages sequences and
  endpoints in batches of about 8 MiB or 65,536 reads, whichever comes
  first. Consecutive worker output shards are already in read order.
  Wall time includes staging and joining workers.
- GPU runs use a 6 MiB pinned input budget and up to 65,536 reads per
  batch. Wall time includes parsing, packing, uploads, compaction, offset
  and result downloads, synchronization and buffer management. Peak
  device bytes sum explicit live buffer capacities per batch, excluding
  runtime pools, transient allocations and host memory.
- Separate profiles time CPU extraction on staged data and GPU passes on
  resident packed inputs. GPU phase times include launch and synchronization
  overhead. Staging combines input, packing and upload. It accounted for
  136 ms on short reads and 83 ms on long reads for count–scan–write.
  Independent phase medians need not sum to the wall median.
- Profiling motivated a grouped scan for short reads and parallel chunks
  within long reads. Both strategies use the same chunk boundaries and
  prefix sum. The result arrays use 64-bit hashes and 32-bit positions.
  No output files are written by the extraction paths.

## Raw rows

Each row contains space-separated integers in this order.

```text
trial mode worker_budget reads bases entries wall_ns compute_ns first_ns scan_ns final_ns download_ns device_bytes temporary_bytes staging_ns
```

Modes 0–3 are single CPU, multicore CPU, count and gather. Trial −1 checks
correctness and 0 warms up. Trials 1–5 measure wall time and −2 through
−6 profile compute. The worker budget applies to multicore only.
