# BAM validation profile

On the [two 1000 Genomes files](README.md#inputs-and-checks), checked
filtering throughput increased by 15.2% on each file compared with
`6720e543`. Samtools still completed the same filter in less time.

## End-to-end results

Median seconds across three warm scans on CPU 8 of a Core i7-13700K,
Linux x86-64, Mojo 1.3.0 and libdeflate 1.27. The order of the three
readers rotated each round. The [18 raw observations](validation.csv)
include all runs, including the slower third optimized chromosome 20 scan.

| Input | Phase 5 | Optimized | samtools 1.25 | Reduction in BlazeSeq time |
| --- | ---: | ---: | ---: | ---: |
| HG00096 chr11 | 2.807 | 2.437 | 1.905 | 13.2% |
| HG00097 chr20 | 2.587 | 2.245 | 1.736 | 13.2% |

The [filter and timing boundaries](README.md#timing) match the codec
benchmark. All readers returned 6,086,595 hits on chr11 and 5,623,423 on
chr20. The optimized reader took 27.9% and 29.3% longer than samtools.
These results cover two short-read files on one CPU.
The optimized reader matched the mandatory fields in the samtools SAM
rendering of every record on both files (12,381,646 records total).

## Where the time went

To remove BGZF and file I/O from the measured loop, the
[decode benchmark](validation.mojo) retains the first 500,000 validated
record bodies and their boundaries. It repeats the same flag and MAPQ
filter seven times, decoding and validating each record on every pass.

| Input | Phase 5 median | Optimized median | Hits per pass |
| --- | ---: | ---: | ---: |
| HG00096 chr11 | 71.40 ms | 45.69 ms | 457,624 |
| HG00097 chr20 | 69.69 ms | 44.99 ms | 470,266 |

Hardware sampling was unavailable. In a separate diagnostic experiment
on these prevalidated samples, omitting auxiliary validation reduced
median loop time by 63–66%. Omitting quality validation saved 19–22%.
Those estimates include compiler effects and should not be added together.
The diagnostic variants were temporary and used a flag and MAPQ checksum.

The production decoder keeps all checks. It uses BlazeSeq's bounded SIMD
search for NUL-terminated Z and H tags and checks QNAME and quality bytes
in complete vectors followed by a scalar remainder. A missing quality
field still requires every byte to be 255. Tests cover invalid bytes on
both sides of vector boundaries, unterminated tags, and trailing fields.

A separate differential check compared the phase 5 and optimized decoders
on the first 50 record bodies from each file. For each byte position, the
probe substituted 0, 1, 9, 32, 33, 64, 93, 94, 126, 127, 254 and 255 one
at a time, skipping unchanged bytes. Both decoders agreed on acceptance
and error text for all 417,779 cases, including 136,008 rejections.

## Repeat the comparison

Use the [codec benchmark setup](README.md#reproduce-on-linux) to prepare
`$work` with both inputs and samtools. From the repository root, extract
the baseline package separately and use the same benchmark source for
both revisions.

```bash
mkdir -p "$work/base"
git archive 6720e543 blazeseq | tar -xf - -C "$work/base"
for path in "$work"/chr*.bam; do
    for src in "$work/base" .; do
        taskset -c 8 pixi run mojo run -I "$src" --Werror benchmark/alignments/validation.mojo "$path"
        taskset -c 8 pixi run mojo run -I "$src" --Werror benchmark/alignments/scan.mojo bam libdeflate "$path"
    done
    taskset -c 8 env LD_LIBRARY_PATH="$PWD/.pixi/envs/default/lib" "$work/standard/samtools" view -@ 0 -c -F 2308 -q 30 "$path"
done
```

The decode program prints sample size, filter hits and elapsed nanoseconds.
The scan prints filter hits and elapsed nanoseconds. For end-to-end trials,
time the samtools process with a monotonic wall clock and rotate reader
order across three repetitions. Use the same available CPU for every run.
