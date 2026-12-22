# Encoded field access and retained BAM storage

**22 December 2026 · Intel Core i7-13700K · CPU 8 · one thread · pre-inflated BAM**

Against [d223f679](https://github.com/MoSafi2/BlazeSeq/commit/d223f679), the
first score and first logical operation took **17.3–22.5% less elapsed
time on views** and **17.7–29.5% less on reused records**. This
includes reading the whole file. Counting records and retaining bytes alone
changed little. The BAM owner shrank from 200 to 72 bytes on x86-64.
The list's heap allocation is additional.

[Raw measurements](field-access.csv) · [Validation contract](deferred-validation.md) · [Input hashes](../../../docs/alignment-phase2.md#reproduction-notes)

## Scores and CIGARs

All tables use median wall milliseconds over five trials unless indicated.
The [field driver](../field_access.mojo) reads every record. It sums numeric
scores and `256 * op.length + op.kind.code` to make the output observable.
For each file, aggregate checksums matched across storage types, builds
and equivalent loops.
The two first-element columns skip missing fields. Earlier code reads the
first operation with a loop and an immediate break. The new code uses
`ops[0]`. Both use `scores[0]` for quality.

`for` consumes all scores and operations after validating each field at
loop entry. The cursor consumes the same values incrementally through
`while case .some(...)`. On valid files a single pass can cost more CPU
than SIMD validation followed by a simple loop. The cursor supports early
exit and typed errors after a valid prefix.

### AlignmentView

| BAM | First before | First now | Change | For before | For now | Change | Cursor |
|---|---:|---:|---:|---:|---:|---:|---:|
| chr11 | 356.91 | 295.18 | -17.3% | 552.74 | 516.59 | -6.5% | 618.66 |
| HiFi | 57.20 | 45.76 | -20.0% | 146.49 | 132.75 | -9.4% | 219.86 |
| Long RNA | 100.21 | 77.64 | -22.5% | 107.08 | 106.23 | -0.8% | 169.00 |
| ONT 5mC | 25.91 | 21.20 | -18.2% | 32.85 | 31.59 | -3.8% | 32.57 |

### AlignmentRecord

| BAM | First before | First now | Change | For before | For now | Change | Cursor |
|---|---:|---:|---:|---:|---:|---:|---:|
| chr11 | 570.32 | 402.25 | -29.5% | 756.54 | 627.26 | -17.1% | 739.76 |
| HiFi | 63.61 | 52.38 | -17.7% | 154.89 | 138.22 | -10.8% | 225.62 |
| Long RNA | 128.56 | 95.66 | -25.6% | 135.32 | 126.24 | -6.7% | 190.37 |
| ONT 5mC | 34.57 | 27.28 | -21.1% | 41.49 | 37.55 | -9.5% | 38.75 |

## Scan, retention and decoding

The [stage driver](../stages.mojo) measures each operation separately.
A scan counts bounded views. Retention uses `read_into(record)` and
sums sequence lengths. Both include framing and input. Full decoding
sums sequence, quality, CIGAR and tag counts. The 1M control overlaps
chr11 and is excluded from all ranges.

noodles-bam 0.101.0 scans into a reusable record and fully decodes into
RecordBuf. HTSlib 1.25 scans into bam1_t. Its full pass includes the
[C++ adapter](../readers/hts.cpp) to expand bases, scores, CIGAR and
auxiliary fields. Scan checks and storage semantics differ across libraries.
Only BlazeSeq has the paired retained-owner and field workloads.

| BAM | Rows | View before | View now | HTSlib scan | noodles scan | Owner before | Owner now |
|---|---:|---:|---:|---:|---:|---:|---:|
| chr11 | 6,412,020 | 213.22 | 211.11 | 289.76 | 210.77 | 290.95 | 295.27 |
| HiFi | 26,297 | 45.62 | 45.13 | 48.01 | 47.13 | 51.50 | 51.39 |
| Long RNA | 554,208 | 70.78 | 70.59 | 81.69 | 70.78 | 85.88 | 85.94 |
| ONT 5mC | 161,955 | 19.04 | 19.03 | 16.32 | 12.97 | 24.20 | 24.24 |
| 1M chr11 | 1,000,000 | 42.23 | 42.01 | 49.74 | 36.97 | 55.05 | 55.23 |

| BAM | Decoded before | Decoded now | HTSlib + adapter | noodles RecordBuf |
|---|---:|---:|---:|---:|
| chr11 | 1,241.75 | 1,220.24 | 1,194.98 | 1,555.48 |
| HiFi | 110.89 | 108.28 | 247.55 | 91.52 |
| Long RNA | 284.35 | 282.99 | 405.95 | 335.64 |
| ONT 5mC | 89.36 | 88.04 | 93.63 | 121.06 |
| 1M chr11 | 201.99 | 199.04 | 191.92 | 249.14 |

## Retired user instructions per record

Median of three separate counter runs. The first-element and full-field columns use borrowed views.

| BAM | View | Owner before | Owner now | First before | First now | For | Cursor | Decoded |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| chr11 | 234.8 | 506.2 | 509.2 | 625.1 | 420.3 | 1,419.4 | 2,125.7 | 4,279.1 |
| HiFi | 644.2 | 4,213.4 | 4,218.4 | 13,563.2 | 826.4 | 117,254.8 | 235,571.5 | 83,521.8 |
| Long RNA | 251.1 | 771.3 | 776.4 | 1,081.9 | 429.1 | 1,476.8 | 5,446.9 | 9,477.8 |
| ONT 5mC | 291.0 | 832.7 | 837.8 | 879.4 | 478.2 | 1,980.2 | 2,631.4 | 9,493.5 |

## Cursor inlining control

The initial optimized executable kept both cursor calls out of line. Only the two BAM cursor steps gained `@inline(.always)`. The field workloads were then rebuilt and remeasured.

| BAM | View before inlining | View after | Owner before inlining | Owner after |
|---|---:|---:|---:|---:|
| chr11 | 1,309.68 | 618.66 | 1,414.18 | 739.76 |
| HiFi | 595.94 | 219.86 | 601.40 | 225.62 |
| Long RNA | 176.93 | 169.00 | 196.50 | 190.37 |
| ONT 5mC | 54.43 | 32.57 | 59.53 | 38.75 |

## Correctness checks

- All 146 SAM/BAM tests passed, including 14 field-access tests also run at `-O3`. The compiler rejected all 66 negative examples, including stale cursors and cross-format reuse.
- The differential suite compared 164 fixture records, 1,548 tags, 119 indexed queries and 125,614 pileup entries. All 14 harness tests passed and the [80-case validation matrix](deferred-validation.csv) was unchanged.
- On the [seed 67 subsamples](../../../docs/alignment-phase2.md#verification), all five BlazeSeq paths matched HTSlib and noodles on chr11 (12,886 records each in BAM and SAM), Long RNA (5,501) and ONT (3,285). The noodles SAM formatter again rejected nonfinite HiFi values. All five paths matched HTSlib on the entire HiFi sample (535 records and 6,237 tags). No HiFi records were filtered from timing.

## Reproduction

- Run the [same input preparation](../../../docs/alignment-phase2.md#reproduction-notes). Verify all four input hashes and the overlapping chr11 prefix. Decompress with `gzip -dc` outside timing. The HTSlib EOF-marker warning is expected on bare BAM.
- Build with Mojo 1.3.0 (421b1046), `pixi run mojo build --Werror -O3 -g1 -I . benchmark/alignments/field_access.mojo -o fields`. Build the stage driver with the same flags in each checkout. The baseline field driver substitutes `AlignmentRecord()` for `reader.Record()`, loops once for the first operation and omits the unavailable cursor mode.
- Run `fields file.raw first view`, substituting `loops` or `cursor` and `record` as appropriate. For the other drivers use the [prior post-inflation protocol](bam-after-inflation.md#method), including its distributed Bioconda HTSlib binary with the same SHA-256. No BGZF decompression or SAM rendering is timed.
- Pin [measure](measure.c) and its child to CPU 8. Include startup, header, buffered reads and teardown. Shuffle one warm-up and five timed rounds. Collect three separate `perf stat` rounds with `cpu_core/instructions/u,cpu_core/cycles/u`. Small differences on this shared host are inconclusive.
- The CSV records each phase in execution order. `initial` contains 90 workloads per round after both API changes. `inlined` repeats all 40 field workloads per round with the final cursor build. Stage runs do not call either cursor. Rebuilding the stage binary changed one byte in its code section, a source line number on the slice assertion path.
