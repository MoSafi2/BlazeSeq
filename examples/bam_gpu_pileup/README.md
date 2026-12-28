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

## Run the pileup benchmark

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
