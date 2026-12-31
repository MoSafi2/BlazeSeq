# BAM GPU benchmarks

These drivers exercise the public reader, field accessors, gather and writer.
The [coverage and pileup example](../../../examples/bam_gpu_pileup/README.md)
walks through the kernels. The [I/O notes](../../../docs/sam-bam.md#stream-bam-to-the-gpu)
explain ownership, validation and transfer order.

## Reproduce

From the repository root in a Pixi shell with samtools 1.25 available,
generate the small synthetic input and run the paired drivers. The scripts
also accept a second BAM dataset as their single optional argument.

```bash
b=benchmark/alignments/gpu
python tests/alignments/datasets.py --records 100000 --length 150 --seed 67 --rich
bash "$b/run_fields.sh"
bash "$b/run_gather.sh"
bash "$b/run_rewrite.sh"
```

Generate the million-row file and run the framing and aggregation sweeps.
The resident benchmarks retain whole datasets. Use a sample that fits RAM
and VRAM. The streaming example processes bounded batches.

```bash
d=$(mktemp -d)
PYTHONPATH=tests/alignments python -c "from pathlib import Path; from datasets import generate; generate(Path('$d/reads.sam'), 1000000, 67, 150, True)"
samtools view -b --no-PG -o "$d/reads.bam" "$d/reads.sam"
for name in device_framing pipeline pileup; do
    mojo build -I . --Werror "$b/bam_$name.mojo" -o "$d/$name"
done
"$d/device_framing" "$d/reads.bam" 5 > "$d/reader.csv"
"$d/pipeline" "$d/reads.bam" ref 1 1000150 5 > "$d/pipeline.csv"
"$d/pileup" "$d/reads.bam" ref 1 1000150 5 > "$d/pileup.csv"
```

Group CSV rows by workload, path or framing mode, worker count and lane
count where present. Take the median of `ns` divided by one million. For
the file comparison exclude resident rows and use 32 lanes for GPU pileup.
To repeat the long-read comparison, pass your HiFi BAM to `device_framing`
with three trials.

## Compare the pileup command line

Run in a Pixi shell with samtools 1.25 on PATH.
The generator below writes into a fresh temporary directory. The large
CLI test needs additional time and disk space.

```bash
mojo build -I . examples/bam_gpu_pileup/main.mojo -o /tmp/bam-pileup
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

## Portability

Run `bash benchmark/alignments/gpu/check_portability.sh gfx942 gfx1100` to
cross-compile the BAM device tests for AMD GPUs.
