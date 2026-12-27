# BAM coverage and nucleotide pileup

Start with coverage to learn how to walk a CIGAR on the GPU. Use pileup
to see where parallel work on individual bases pays off. Both modes use
the same streaming BAM reader and keep the counters on device across batches.

## Run the example

From the repository root, build once and check both modes against the
single-threaded CPU implementation. The fixture has a soft clip and an
insertion. Its first five positions have depths 1, 1, 1, 0, 0.

```bash
pixi run mojo build -I . examples/bam_gpu_pileup/main.mojo -o /tmp/bam-pileup
bam=tests/test_data/alignment/reads.bam
/tmp/bam-pileup "$bam" chr1 1 5 --check
/tmp/bam-pileup "$bam" chr1 1 5 --pileup --gpu-framing --check
/tmp/bam-pileup "$bam" chr1 1 5 --pileup --mapq 30 --baseq 20 --cpu
```

Pass a BAM path, reference name and **1-based inclusive** start and end.
The default runs aggregation on the GPU with CPU framing. Add `--gpu-framing` to discover record boundaries on the GPU for either workload. Use `--cpu` for the CPU path or `--check` to
compare every counter before printing. Workers default to the logical CPUs
visible to Mojo, capped at the reader limit of 64. Set `--workers N` to override. This controls BGZF decoding
and, in CPU mode, the maximum aggregation parallelism. With one worker the
CPU uses a serial loop without atomics.

Output is headerless TSV, including zero-depth positions.

| Mode | Columns in order |
|---|---|
| Coverage | reference, position, depth |
| `--pileup` | reference, position, depth, A, C, G, T, N, deletions, forward, reverse, Phred sum |

- Both modes count `M`, `=` and `X`. Only `D` contributes to the separate
  deletion count. Skips, insertions, clipping and padding contribute no depth.
- Both exclude unmapped, secondary, QC-failed and duplicate records (0x704).
  Supplementary records count. Overlapping mates count independently.
- `--mapq` uses the raw BAM value, including 255 for unavailable. Pileup
  also accepts `--baseq` (0–93). Both thresholds are inclusive and default
  to zero. Missing qualities count as zero. Deletions have no base filter.
- Bases use the stored BAM orientation. N includes ambiguous codes, literal
  `=` bases and absent sequence. Depth equals A+C+G+T+N and forward+reverse.
  No reference, BAQ, overlap correction or depth cap is applied.

## How it works

[main.mojo](main.mojo) resolves the reference ID and prints results.
[aggregate.mojo](aggregate.mojo) streams the entire BAM without an index.
The example works with unsorted records too. The device reader stages
native records asynchronously and reuses the device batch on one stream.

Coverage assigns one thread per alignment. Each clipped aligned run adds
one at its start and subtracts one just beyond its end. A host prefix sum
after download reconstructs depth. This efficient CPU algorithm makes the
extra GPU transfers hard to justify for coverage alone.

Pileup assigns 32 threads per alignment. Each thread handles every 32nd
base of a run. Independent relaxed atomic adds are safe because readers
wait for all updates to finish. Only the aggregate arrays return to the
host. Memory for the counters is about 8 bytes per requested position for
coverage and 64 for pileup, on each of host and device. Choose an interval
that fits. The input BAM itself can exceed VRAM. A small interval still
requires a full scan.

## Performance

The [framing and upload benchmark](../../benchmark/alignments/gpu/README.md) compares `--gpu-framing` on and off at 1, 2, 4, 8, 16 and 24 workers. Both paths use the same GPU aggregation kernels. The older CPU versus GPU measurements below used CPU framing.

On an RTX 4070 and i7-13700K, **pileup was 1.97× faster on GPU including
process startup** for a dense five-million-record synthetic test. On a
100,000-record file startup dominated. For coverage the CPU won both CLI tests.

### Fresh processes

Median milliseconds including startup, device setup, reading, aggregation,
formatting TSV to the null sink and exit. The example used automatic
workers (24 here). Each path had one warmup and five trials for 100k or
three for 5M. The 5M test merged five copies of the 1M synthetic BAM to
increase depth. Repeated records compress especially well.

| Records | Mode | CPU | GPU | samtools 1.25 |
|---:|---|---:|---:|---:|
| 100k | Coverage | 33.57 | 485.29 | 22.22 |
| 100k | Pileup | 58.15 | 477.01 | 135.76 |
| 5M | Coverage | 312.50 | 846.94 | 480.40 |
| 5M | Pileup | 1832.95 | 932.23 | 6555.06 |

The samtools columns are context. `depth` emits the same three columns.
`mpileup` formats individual observations and qualities, a different output
from aggregate counters. Both samtools commands used indexed regions.
On the 100k synthetic fixture all 100,150 positions matched depth and the
counts derived from mpileup with BAQ, overlap removal and depth limits off.

### Inside an initialized process

One million 150-base synthetic records, positions 1–1,000,150. Median ms
over five measured trials per configuration after a warmup. Each entry
uses the fastest median for that path across the worker sweep.

| Mode and timing | CPU serial | CPU multicore | GPU | CPU multicore / GPU |
|---|---:|---:|---:|---:|
| Coverage, file to arrays | 137.34 | 23.35 | 35.20 | 0.66× |
| Coverage, resident updates | 21.80 | 6.13 | 0.48 | 12.8× |
| Pileup, file to arrays | 596.42 | 228.36 | 46.34 | 4.93× |
| Pileup, resident updates | 485.13 | 182.01 | 9.74 | 18.7× |

File timing includes opening a cached BAM, CPU BGZF and framing, allocating
counters, transfers, kernels, synchronization and coverage prefix sum. It
ends with host arrays before TSV formatting. Resident timing starts with
retained batches and zeroed counters, includes GPU synchronization and
excludes transfers and the coverage prefix sum. The benchmark retains the
whole input on host and device for this comparison. Every result is checked
against the serial CPU outside the timers.

The [benchmark](../../benchmark/alignments/gpu/bam_pileup.mojo) sweeps
powers of two up to the detected CPU count, including the final count.
Pileup with one GPU thread per read took 15.34 ms resident and 48.89 ms
from file. The 32-thread version won both on the million-record input.
[Raw measurements](https://github.com/MoSafi2/BlazeSeq/tree/8ab0d74b6b214e632801738507a6ecc5dfe248c3/benchmark/alignments/gpu/results/pileup/) include
each worker count, both GPU layouts and the separate CLI controls.

### Reproduce

Run in a Pixi shell with samtools 1.25 on PATH and the example built as above.
The generator below writes into a fresh temporary directory. The large
CLI test needs additional time and disk space.

```bash
pixi shell
b=benchmark/alignments/gpu
d=$(mktemp -d)
mojo build -I . "$b/bam_pileup.mojo" -o "$d/bench"
for n in 100000 1000000; do
    PYTHONPATH=tests/alignments python -c "from pathlib import Path; from datasets import generate; generate(Path('$d/$n.sam'), $n, 67, 150, True)"
    samtools view -b --no-PG -o "$d/$n.bam" "$d/$n.sam"
    samtools index "$d/$n.bam"
    "$d/bench" "$d/$n.bam" ref 1 "$((n+150))" 5 > "$d/$n.csv"
done
python "$b/pileup_cli.py" /tmp/bam-pileup "$d/100000.bam" 100150
f="$d/1000000.bam"
samtools merge --no-PG -o "$d/dense.bam" "$f" "$f" "$f" "$f" "$f"
samtools index "$d/dense.bam"
python "$b/pileup_cli.py" /tmp/bam-pileup "$d/dense.bam" 1000150 --trials 3
```
