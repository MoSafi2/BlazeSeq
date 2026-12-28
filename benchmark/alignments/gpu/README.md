# BAM GPU benchmarks

These drivers exercise the public reader, field accessors, gather and writer.
The [coverage and pileup example](../../../examples/bam_gpu_pileup/README.md)
walks through the kernels. The [I/O notes](../../../docs/bam-io-primitives.md)
explain ownership, validation and transfer order.

## Results

Intel Core i7-13700K, RTX 4070, Mojo 1.3.0. Times below are medians in
milliseconds after warmup, with the device context already open. Each column
uses the fastest median in its own worker sweep. File timings include reading,
BGZF decompression and transfers required by the workload. Rewrites include
CPU BGZF close. They exclude process startup and output verification. Results
depend on the input, worker count, host bandwidth and GPU.

### File to result

Five trials on 100,000 synthetic 150 bp records with auxiliary tags, using
1, 4, 8 and 16 workers. The last two rows use one million records and the
1, 2, 4, 8, 16 and 24 worker sweep. GPU aggregation uses CPU framing here.

| Task | CPU ms | GPU ms | CPU / GPU |
|---|---:|---:|---:|
| Flag and MAPQ filter | 2.84 | 4.30 | 0.66× |
| GC count | 11.88 | 4.44 | 2.67× |
| Quality scan | 7.04 | 4.54 | 1.55× |
| NM tag | 9.69 | 4.39 | 2.21× |
| Gather in reverse order | 4.03 | 6.34 | 0.64× |
| Rewrite all rows | 19.56 | 21.72 | 0.90× |
| Filter by GC and write | 19.23 | 16.27 | 1.18× |
| Coverage | 25.20 | 36.04 | 0.70× |
| Nucleotide pileup | 214.04 | 41.34 | 5.18× |

Reverse gather took 4.51 ms on resident CPU data and 0.39 ms on resident
GPU data. The file result includes upload and returning the selected records
to the host. A GPU pipeline benefits most when later operations can use
those records directly. The rewrite harness checked paired BAM files byte
for byte. The independent verifier counted 100,000 input rows and 53,359
passing the GC filter.

### CPU versus GPU framing

Both columns use the GPU for the downstream work. The reader-only comparison
checks every uploaded record against the CPU reader outside the timed section.
The pipeline comparison checks every output counter against CPU aggregation.
The two drivers run separate sweeps. Both use the same six worker counts as
the million-row aggregation above.

| Task | CPU framing ms (workers) | GPU framing ms (workers) |
|---|---:|---:|
| Upload one million short reads | 32.84 (8) | 24.80 (16) |
| Upload 26,297 PacBio HiFi reads | 59.17 (16) | 64.49 (16) |
| Short-read coverage | 35.75 (8) | 28.58 (16) |
| Short-read pileup | 38.99 (8) | 34.34 (16) |

Five trials for synthetic input and three for the 550,087,763-byte encoded
HiFi sample. The long-read sample is external. CPU framing remains the
default. Set `gpu_framing=True` to test the alternative on your own files.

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

## Portability and historical experiments

Run `bash benchmark/alignments/gpu/check_portability.sh gfx942 gfx1100` to
cross-compile the BAM device tests. Both AMD targets compiled. Runtime
checks used NVIDIA hardware only. No CUDA-specific codec library is required.

The [research archive](https://github.com/MoSafi2/BlazeSeq/tree/8ab0d74b6b214e632801738507a6ecc5dfe248c3/benchmark/alignments/gpu)
contains the original raw sweeps, candidate framing algorithms, nvCOMP
experiments, sorting and conversion prototypes. The measurements there
predate the current refill behavior.
