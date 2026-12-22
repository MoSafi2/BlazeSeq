# Phase 3 · Sequential BAM batches

**22 December 2026 · Intel Core i7-13700K · Linux x86-64**

[Reader design](../../../docs/alignment-phase3.md) · [Raw trials](batches.csv) · [Benchmark driver](batches.mojo) · [Runner](batch_bench.py)

**Choose the scalar reader for one-core full decoding.** It took 4–8%
less time than decoded batches on each compressed input. With four or
eight cores, decoded batches cut wall time on all four, including HiFi.

**At eight cores**, decoded batches took 427 ms for chr11, 104 ms for
RNA and 38 ms for ONT 5mC. Each beat both peer drivers on those files.
On HiFi, noodles took 107 ms and BlazeSeq took 116 ms. ONT scanning
also favored noodles, 18 ms versus 24 ms for encoded batches.

**After inflation**, doubling from four to eight cores reduced batch
decode time for chr11 and ONT. HiFi and RNA had slightly higher medians.
Whole-file scaling includes parallel inflation and should not be used to
predict field-only scaling.

Median wall time in milliseconds to EOF, three timed trials after a warm-up.
Lower times are better. The speedups in the figure use the one-core batch
time for the same input and workload as the numerator.

![Decoded batch scaling on four real BAMs](batch-scaling.svg)

## Whole BAM

The scalar reader uses the existing BGZF path with caller-side decoding.
The batch reader uses a shared pool for BGZF and decoded fields. Its
encoded traversal does the bounds scan on the caller. All four readers
include open, header, BGZF, framing and teardown.

### Full decode

| Input | Cores | Scalar | Batch | HTSlib | noodles | Scalar / batch |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| HG00096 chr11 | 1 | 2,821.8 | 3,035.1 | 2,992.0 | 3,163.5 | 0.93× |
| HG00096 chr11 | 4 | 2,177.4 | 981.3 | 1,077.2 | 1,435.7 | 2.22× |
| HG00096 chr11 | 8 | 1,760.6 | 426.9 | 1,065.7 | 1,439.4 | 4.12× |
| GIAB HiFi | 1 | 695.2 | 726.4 | 938.3 | 663.0 | 0.96× |
| GIAB HiFi | 4 | 446.0 | 247.1 | 311.8 | 215.7 | 1.80× |
| GIAB HiFi | 8 | 291.7 | 116.1 | 221.1 | 107.4 | 2.51× |
| ENCODE RNA | 1 | 594.8 | 648.8 | 729.9 | 638.8 | 0.92× |
| ENCODE RNA | 4 | 508.8 | 224.5 | 362.7 | 291.3 | 2.27× |
| ENCODE RNA | 8 | 396.4 | 104.2 | 362.6 | 294.2 | 3.80× |
| ONT 5mC | 1 | 184.1 | 196.4 | 191.7 | 214.5 | 0.94× |
| ONT 5mC | 4 | 148.8 | 70.8 | 85.5 | 118.4 | 2.10× |
| ONT 5mC | 8 | 117.3 | 38.1 | 85.4 | 115.9 | 3.08× |

### Native scan

| Input | Cores | Scalar | Batch | HTSlib | noodles | Scalar / batch |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| HG00096 chr11 | 1 | 1,805.5 | 1,813.9 | 2,065.6 | 1,791.6 | 1.00× |
| HG00096 chr11 | 4 | 1,187.6 | 572.4 | 672.7 | 559.2 | 2.07× |
| HG00096 chr11 | 8 | 750.0 | 253.1 | 333.5 | 294.2 | 2.96× |
| GIAB HiFi | 1 | 630.0 | 633.7 | 728.0 | 616.7 | 0.99× |
| GIAB HiFi | 4 | 355.3 | 209.2 | 233.5 | 188.3 | 1.70× |
| GIAB HiFi | 8 | 223.6 | 96.4 | 117.9 | 98.9 | 2.32× |
| ENCODE RNA | 1 | 377.0 | 378.3 | 407.6 | 367.4 | 1.00× |
| ENCODE RNA | 4 | 305.1 | 130.5 | 146.6 | 124.6 | 2.34× |
| ENCODE RNA | 8 | 186.4 | 62.0 | 71.8 | 62.8 | 3.01× |
| ONT 5mC | 1 | 112.8 | 113.8 | 114.3 | 105.1 | 0.99× |
| ONT 5mC | 4 | 82.3 | 43.0 | 38.6 | 32.8 | 1.91× |
| ONT 5mC | 8 | 47.0 | 24.0 | 20.9 | 18.2 | 1.96× |

## After inflation

Each reader consumes the same uncompressed BAM from a warm file, including
the header and record lengths. The scalar, HTSlib and noodles paths and
the BlazeSeq encoded scan have no parallel field processing in this test.
Their columns use one core. Parallel columns measure decoded batches only.

### Full decode

| Input | Scalar 1 | HTSlib 1 | noodles 1 | Batch 1 | Batch 4 | Batch 8 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| HG00096 chr11 | 1,208.3 | 1,209.9 | 1,589.8 | 1,348.3 | 374.0 | 310.3 |
| GIAB HiFi | 111.9 | 249.3 | 96.1 | 147.2 | 65.6 | 67.5 |
| ENCODE RNA | 282.7 | 407.9 | 338.8 | 323.2 | 94.9 | 99.6 |
| ONT 5mC | 89.0 | 92.9 | 122.5 | 97.7 | 35.4 | 24.8 |

### Native scan · one core

| Input | Scalar | Batch | HTSlib | noodles |
| --- | ---: | ---: | ---: | ---: |
| HG00096 chr11 | 202.1 | 216.1 | 299.5 | 217.3 |
| GIAB HiFi | 46.1 | 53.0 | 49.6 | 47.8 |
| ENCODE RNA | 71.2 | 77.7 | 84.9 | 72.4 |
| ONT 5mC | 18.6 | 19.2 | 16.6 | 13.1 |

## Resource use and variation

Whole-file decoded batches on eight cores. CPU/wall is the median of
the per-trial ratios, in core equivalents. RSS is the maximum reported
by the process supervisor across the three trials.

| Input | Records | Min–max ms | CPU seconds | CPU/wall | Peak MiB | vs batch 1 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| HG00096 chr11 | 6,412,020 | 425.0–431.2 | 3.261 | 7.65 | 23.9 | 7.11× |
| GIAB HiFi | 26,297 | 113.1–117.3 | 0.783 | 6.73 | 25.4 | 6.26× |
| ENCODE RNA | 554,208 | 103.7–106.7 | 0.736 | 7.05 | 26.9 | 6.23× |
| ONT 5mC | 161,955 | 37.5–43.3 | 0.217 | 5.72 | 30.2 | 5.16× |

## Measurement contract

- The [same four inputs](../../../docs/alignment-phase2.md#reproduction-notes)
  as Phase 2 include a HiFi prefix. Each process reads its file through EOF.
  Prepare raw BAM with `gzip -dc input.bam > input.raw`. The missing BGZF
  marker warning from HTSlib is expected for those raw streams.
- Native scan counts the records returned by each reader. BlazeSeq counts
  each encoded batch by length after framing and bounds checks. No application
  fields are accessed. Readers differ in copying and validation.
- Full decoding sums sequence length, quality count, logical CIGAR count
  and auxiliary tag count on every record. BlazeSeq uses a reusable
  `DecodedAlignment` or pooled `DecodedAlignmentView`. noodles reuses
  `RecordBuf`. [HTSlib](../readers/hts.cpp) includes the C++ field
  materialization adapter in `decode` mode. These numbers include its cost.
- One child process at a time, CPU affinity prefixes of 8,6,10,12,2,4,14,0
  with one hardware thread per physical performance core. The reader setting
  and `MODULAR_NUM_THREADS` match the affinity size. BlazeSeq batches use
  N−1 background workers and one caller. HTSlib and noodles can create
  additional coordination threads within the same affinity. This compares
  core budgets. Software thread counts differ.
- [measure.c](measure.c) records process wall time, CPU time and RSS.
  Shuffle workload groups and readers per round with seed 67. Each of the
  136 configurations runs once to warm up and three times measured.
  Record counts and workload totals must match the [previous baseline](compact-layout.csv).
  The CSV retains execution order. Shared-host results with three trials
  cannot establish small differences. No CPU counters or cold storage claims.
- Mojo 1.3.0 at `-O3 -g1`, automatic libdeflate selection. Reused the
  [previous peer binaries](compact-layout.md#method-and-interpretation),
  including stock Bioconda HTSlib 1.25 and noodles-bam 0.101.0.
  The original peer drivers take `path threads decode|scan` for HTSlib
  and `path full|scan threads` for [noodles](../readers/src/bin/suite.rs).

The final patch bounded the initial handoff for custom buffers over 256 KiB
and added seek and truncation tests after timing. The measured inputs used
the default 256 KiB capacity. The reported times precede that guard.

## Reproduce

From the repository root, use the [suite supervisor](README.md), the stock
HTSlib driver and the raw-capable noodles driver. Supply directories with
`chr11`, `hifi`, `rna` and `ontmod` files, with `.bam` and `.raw` suffixes.
Select physical CPUs appropriate to the host.

```bash
mkdir -p .pixi/phase3
pixi run mojo build --Werror -O3 -g1 -I . benchmark/alignments/suite/batches.mojo -o .pixi/phase3/blaze
python3 benchmark/alignments/suite/batch_bench.py "$BAM_DIR" "$RAW_DIR" "$HTS" "$NOODLES" --cpus 8,6,10,12,2,4,14,0 --out .pixi/phase3/trials.csv
```
