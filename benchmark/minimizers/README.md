# FASTQ to compact minimizer sketches

The example uses count–scan–write on an RTX 4070. Both columns compare
it with the 16-worker CPU implementation on a Core i7-13700K.

| Workload | Overall | Minimizer-only |
|---|---:|---:|
| 150 bp | 3.00× | 18.77× |
| 5–40 kb | 4.58× | 22.25× |
| **Geometric mean** | **3.71×** | **20.44×** |

**Overall** measures from opening FASTQ to the final host-visible sketch.
**Minimizer-only** measures extraction and compaction on resident inputs,
including all GPU passes. It excludes file reads, FASTQ parsing, input
staging, DNA packing and transfers. Each speedup divides the median CPU
time by the median GPU time for the same workload and timing boundary.

Inputs were synthetic, uncompressed files on tmpfs. Storage, data
distribution and hardware can change the result.

## Reproduce

Run from the repository root. Each full workload targets **3 billion
bases**. The short file contains 20 million reads. The variable-length
file ends after the first complete read that reaches the target.
The [small example](../../examples/minimizers_gpu/README.md) still uses
3 million bases per dataset.

Allow 6.5 GB for one input at a time, or 13 GB to keep both. Use a fresh
directory on tmpfs to reproduce the storage conditions. On Linux, the
commands below keep the executable outside `/dev/shm` so they also work
when that filesystem is mounted with `noexec`.

```bash
set -eu
data=$(mktemp -d /dev/shm/minimizers.XXXXXXXX)
work=$(mktemp -d)
pixi run mojo build --Werror -O3 -I . benchmark/minimizers/main.mojo -o "$work/bench"
for name in short long; do
    python3 examples/minimizers_gpu/generate.py "$data" --full --dataset "$name"
    "$work/bench" "$data/$name.fastq" > "$work/$name.txt"
    rm "$data/$name.fastq"
done
rmdir "$data"
python3 benchmark/minimizers/report.py "$work/short.txt" "$work/long.txt"
```

To inspect the recorded runs without a GPU, run
`python3 benchmark/minimizers/report.py benchmark/minimizers/results/{short,long}.txt`
in Bash. Add `--details` for both GPU strategies, raw timings and memory use.

## Results

Mojo 1.3.0 (421b1046), NVIDIA driver 580.196.07, Linux x86-64.
Wall time and compute time are separate medians of five runs in ms.
Ranges are the smallest and largest wall times. Throughput uses input bases.

| Reads | Path | Wall ms | Range ms | Compute ms | M bases/s | Peak device buffers MiB |
|---|---|---:|---:|---:|---:|---:|
| 150 bp | CPU single | 33668.51 | 33645.01–33672.39 | 33048.66 | 89.1 | — |
| | CPU 16 workers | 5312.10 | 5251.36–5824.33 | 4412.97 | 564.7 | — |
| | GPU count–scan–write | 1767.98 | 1738.12–1773.01 | 235.08 | 1696.9 | 31.3 |
| | GPU extract–scan–gather | 1767.64 | 1760.68–1777.29 | 231.96 | 1697.2 | 61.3 |
| 5–40 kb | CPU single | 36445.39 | 36373.04–36461.32 | 35846.62 | 82.3 | — |
| | CPU 16 workers | 6213.43 | 6094.30–6574.96 | 5373.37 | 482.8 | — |
| | GPU count–scan–write | 1356.56 | 1344.64–1370.21 | 241.47 | 2211.5 | 61.0 |
| | GPU extract–scan–gather | 1335.67 | 1330.92–1365.46 | 237.56 | 2246.1 | 119.0 |

The geometric mean speedup over multicore was 3.710× for count–scan–write
and 3.739× for extract–scan–gather. Their ranges overlap. The
[example](../../examples/minimizers_gpu/README.md) uses count–scan–write
for both workloads because it also avoids 30.0 and 57.9 MiB of temporary
storage. It recomputes minimizers after the scan. Gather stores candidates
in per-chunk regions and copies them into compact arrays after the same scan.

The CPU spent most of its time extracting
sketches. The GPU pipeline spent most of its time preparing the input.

## Where the GPU path spends time

This separate diagnostic build times count–scan–write with extra barriers
between transfers. Values are means of five warm runs so the rows add up
before rounding. Percentages use the diagnostic total for each workload.
Use the uninstrumented wall medians above for speedups.

| Phase | 150 bp ms | Share | 5–40 kb ms | Share |
|---|---:|---:|---:|---:|
| File reads | 495.25 | 27.3% | 472.30 | 34.9% |
| FASTQ scan, validation and staging¹ | 666.33 | 36.7% | 201.03 | 14.9% |
| DNA2N packing | 122.71 | 6.8% | 124.25 | 9.2% |
| Upload bases and endpoints | 63.04 | 3.5% | 64.74 | 4.8% |
| Count minima | 94.23 | 5.2% | 92.14 | 6.8% |
| Exclusive scan | 40.67 | 2.2% | 27.35 | 2.0% |
| Write sketches | 94.41 | 5.2% | 107.54 | 8.0% |
| Download offsets | 7.79 | 0.4% | 6.24 | 0.5% |
| Allocate host outputs | 0.55 | <0.1% | 0.33 | <0.1% |
| Download hashes | 150.17 | 8.3% | 168.19 | 12.4% |
| Download positions | 77.30 | 4.3% | 85.67 | 6.3% |
| Other setup and synchronization² | 3.16 | 0.2% | 1.93 | 0.1% |
| Total | 1,815.62 | 100.0% | 1,351.71 | 100.0% |

The two inputs contain nearly the same number of bases. Short reads
require processing 20 million records instead of 186,511. The scan,
validation and staging group took 465 ms longer on short reads. The
packing and upload times changed by less than 2 ms each.

¹ Host fill time minus file reads and packing. This includes scanning,
validation, buffer management and copying bases into staging scratch.
Timing every record separately would perturb the short-read run.

² The remainder includes opening the reader, device buffer preparation,
other synchronization and the batch loop. File time measures reads from
tmpfs. Upload and download times include host submission and waiting.

[Diagnostic samples](results/detail.csv) are in nanoseconds. The probe
timed `FileReader.read_into`, each `_pack` call and `DeviceBatches._fill`.
It synchronized after slot upload, each kernel phase, host output allocation
and each download. The extra probes were confined to a temporary build.

## Inputs and verification

The generator samples ACGT uniformly with seed 42. Long lengths use a
separate seed 41, log-normal median 15 kb before truncation and log-space
standard deviation 0.4. Reject lengths outside 5–40 kb and finish the
last read. This models HiFi-inspired length variation only.

| File | Reads | Bases | Verified entries |
|---|---:|---:|---:|
| [Short run](results/short.txt) | 20,000,000 | 3,000,000,000 | 478,295,330 |
| [Long run](results/long.txt) | 186,511 | 3,000,003,929 | 544,973,171 |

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
  1,325 ms on short reads and 877 ms on long reads for count–scan–write.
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
