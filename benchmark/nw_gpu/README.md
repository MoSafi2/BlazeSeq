# FASTQ to Needleman–Wunsch scores

The [example](../../examples/nw_gpu/README.md) computes one global alignment
score per read against `ACGT` repeated ten times. Both the CPU and GPU
evaluate the full dynamic programming matrix with a 40-base reference.
The result is a score only. No traceback or read mapping is performed.

## Results

| Input | Reads | Overall | Alignment-only |
|---|---:|---:|---:|
| 150 bp | 20,000,000 | 8.71× | 85.94× |
| 5–40 kb | 186,511 | 10.18× | 23.20× |
| **Geometric mean** | — | **9.41×** | **44.66×** |

Median times over five runs in milliseconds.

| Input | CPU overall | GPU overall | CPU alignment | GPU alignment |
|---|---:|---:|---:|---:|
| 150 bp | 12,831.10 | 1,473.76 | 11,952.33 | 139.08 |
| 5–40 kb | 14,872.10 | 1,461.52 | 14,218.79 | 612.79 |

- **Overall** divides the median multicore wall time by the median GPU
  wall time, from opening FASTQ to consuming the scores on the host.
  Both paths sum scores in input order. GPU time includes packing, uploads,
  kernel launches, score downloads and synchronization.
- **Alignment-only** divides median CPU scoring time over staged sequences
  by median GPU scoring time on device-resident DNA2N batches. It includes
  CPU worker dispatch and GPU kernel launch and synchronization. It excludes
  file handling, staging, transfers and the final checksum.

The measurements use an i7-13700K with 16 workers, an RTX 4070, Mojo
1.3.0 and uncompressed synthetic FASTQ on Linux tmpfs. The CPU uses
a scalar row per read with parallelism across reads. These ratios apply
to the implementations here. The repetitive, short reference is a
deliberate constraint. Every long read in this run reached the maximum
possible score for its length (80 minus the query length). The score
sum was −2,985,083,049 for 186,511 reads totaling 3,000,003,929 bases.
Both implementations still evaluate every cell. These figures do not
predict performance for alignment against a long genome.

## Reproduce

Run from the repository root. The [shared generator](../../examples/minimizers_gpu/generate.py)
uses the same seeds and 3-billion-base targets as the minimizer benchmark.
Use a fresh directory with at least 6.5 GB available per input.

```bash
set -eu
data=$(mktemp -d /dev/shm/nw.XXXXXXXX)
work=$(mktemp -d)
pixi run mojo build --Werror -O3 -I . benchmark/nw_gpu/main.mojo -o "$work/bench"
for name in short long; do
    python3 examples/minimizers_gpu/generate.py "$data" --full --dataset "$name"
    "$work/bench" "$data/$name.fastq" > "$work/$name.txt"
    rm "$data/$name.fastq"
done
rmdir "$data"
python3 benchmark/nw_gpu/report.py "$work/short.txt" "$work/long.txt" --details
```

To summarize the [short](results/short.txt) and [long](results/long.txt)
runs without a GPU, run the following in Bash.

```bash
python3 benchmark/nw_gpu/report.py benchmark/nw_gpu/results/{short,long}.txt
```

## Verification and raw rows

The initial, untimed CPU run retains an Int32 score for each read
(80 MB for 20 million reads). The GPU warmup checks every score against
this array. The example uses an independent two-row CPU implementation.
Each of five timed rounds rotates the starting mode and checks read
count, base count and score sum against the warmup.

The CPU stages up to 65,536 reads or approximately 8 MiB of sequences
per batch. The GPU adapter uses a 128 MiB pinned input budget across
two slots and a 65,536-read limit. The benchmark reuses the device
batch and transfers only live scores. Memory budgets refer to staging,
not the total size of the process.

The raw files store times in nanoseconds. Mode 0 records both CPU
times. Mode 1 measures GPU wall time without intermediate barriers.
Mode 2 synchronizes before and after each kernel for alignment-only
timing. Context creation, FASTQ generation and exact checks are untimed.
