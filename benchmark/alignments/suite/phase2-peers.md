# Phase 2 · BlazeSeq, HTSlib and noodles

> Historical results with eager validation. See the [current reader contract
> and paired measurements](deferred-validation.md).

Benchmark of [`e3b8a50e`](https://github.com/MoSafi2/BlazeSeq/commit/e3b8a50eda007d562c80290e10aa929cb42d23a7)
on one Intel Core i7-13700K performance core. [Raw trials](phase2-peers.csv)
include wall time, CPU time, peak RSS, counts and throughput.

BlazeSeq took the least time to decode long RNA and the plain SAM
prefix. HTSlib with the C++ adapter led on short-read BAM and ONT 5mC.
Noodles led on HiFi and had the lowest median scan time on all six inputs.
For each workload, the ordering of BlazeSeq relative to each peer was the
same in every measured round.

## Reused, fully decoded records

Median seconds to EOF. Each percentage is
`100 × (BlazeSeq seconds / peer seconds − 1)`. Negative values favor BlazeSeq.

| Input | Records | BlazeSeq | HTSlib | noodles | vs HTSlib | vs noodles |
|---|---:|---:|---:|---:|---:|---:|
| HG00096 chr11 | 6,412,020 | 2.829 | 2.719 | 3.169 | +4.0% | -10.7% |
| GIAB HiFi prefix | 26,297 | 0.690 | 0.818 | 0.665 | -15.7% | +3.6% |
| ENCODE long RNA | 554,208 | 0.601 | 0.699 | 0.637 | -14.0% | -5.5% |
| ONT 5mC | 161,955 | 0.189 | 0.166 | 0.216 | +14.2% | -12.3% |
| 1M SAM | 1,000,000 | 0.327 | 0.355 | 0.542 | -8.0% | -39.7% |
| 1M BAM | 1,000,000 | 0.445 | 0.421 | 0.490 | +5.8% | -9.2% |

## Native record scans

Median seconds to EOF, counting records through the ordinary reader API.
The readers differ in how many checks and conversions happen before a
record is returned.

| Input | Records | BlazeSeq | HTSlib | noodles | vs HTSlib | vs noodles |
|---|---:|---:|---:|---:|---:|---:|
| HG00096 chr11 | 6,412,020 | 2.229 | 1.849 | 1.793 | +20.6% | +24.3% |
| GIAB HiFi prefix | 26,297 | 0.642 | 0.621 | 0.617 | +3.4% | +4.0% |
| ENCODE long RNA | 554,208 | 0.450 | 0.385 | 0.368 | +16.8% | +22.1% |
| ONT 5mC | 161,955 | 0.140 | 0.110 | 0.107 | +27.7% | +31.4% |
| 1M SAM | 1,000,000 | 0.235 | 0.219 | 0.212 | +7.6% | +11.0% |
| 1M BAM | 1,000,000 | 0.351 | 0.285 | 0.274 | +23.4% | +28.1% |

## Where the difference appears

On chr11, BlazeSeq took **0.381 s longer than HTSlib to scan**. Its
additional time for full decoding was 0.600 s, compared with 0.871 s
for the HTSlib adapter. That recovered 0.271 s of the scan gap, leaving
0.110 s between full-decode medians. Against noodles the same pattern
reversed the ranking. BlazeSeq took 0.436 s longer to scan and 0.340 s
less to fully decode. Differences use unrounded medians.

Each cell below gives **full minus scan (s) / peak RSS (MiB) / elapsed
MAD (ms)**. RSS is the median of process peaks for full decoding. MAD is
the median absolute deviation of the five full-decode times.

| Input | BlazeSeq | HTSlib | noodles |
|---|---:|---:|---:|
| HG00096 chr11 | 0.600 / 11.8 / 10.6 | 0.871 / 4.8 / 3.3 | 1.376 / 3.1 / 6.1 |
| GIAB HiFi prefix | 0.048 / 12.5 / 1.0 | 0.197 / 5.0 / 2.2 | 0.048 / 3.5 / 0.4 |
| ENCODE long RNA | 0.152 / 11.8 / 0.3 | 0.315 / 5.0 / 1.8 | 0.268 / 3.1 / 0.8 |
| ONT 5mC | 0.049 / 15.3 / 0.3 | 0.056 / 8.9 / 0.3 | 0.109 / 5.2 / 1.1 |
| 1M SAM | 0.092 / 11.7 / 1.2 | 0.137 / 4.8 / 0.9 | 0.330 / 3.0 / 3.0 |
| 1M BAM | 0.094 / 11.9 / 0.5 | 0.136 / 4.9 / 1.3 | 0.216 / 3.1 / 1.0 |

Full minus scan compares two end-to-end workloads. It includes differences
in validation, storage and control flow. It cannot isolate a single
decoder function. On HiFi, the extra time was about 48 ms for both
BlazeSeq and noodles, leaving most of their full-decode difference in
the scan. Across the six inputs, BlazeSeq used more peak process memory.
The measurement includes runtime and library overhead.

The [follow-up measurements](phase2-scan/README.md) separate BGZF
delivery, record framing and structural checks. The [validation
matrix](validation-matrix.md) compares when each reader rejects a record.

## What the drivers measure

| Driver | Scan | Full |
|---|---|---|
| [BlazeSeq](blaze.mojo) · Mojo 1.3.0 | Checked borrowed `next_view()` | Reused `DecodedAlignment` via `read_into`, including resolved reference names |
| [HTSlib 1.25](../readers/hts.cpp) · GCC 15.2 | `sam_read1` into one `bam1_t` | Same read followed by a C++ adapter that expands sequence, copies qualities, decodes CIGAR and materializes tags |
| [noodles](../readers/src/bin/suite.rs) · Rust 1.95 | Reused native `Record` via `read_record` | Reused `RecordBuf` via `read_record_buf` |

The HTSlib full time includes the adapter. Its integer arrays go through
`bam_auxB2i` into 64-bit elements. BlazeSeq keeps the stored numeric widths.
Native BAM scans can leave packed fields for later. All paths include
file open, header, sequential reading and teardown. No text output of
records, index lookup or pileup runs inside the timed interval.

All drivers agreed on the record counts and on the full workload's sum
of base, quality, logical CIGAR operation and tag counts. [Field-level
verification](../../../docs/alignment-phase2.md#verification) is separate
and documents the HiFi nonfinite-float limitation of the noodles SAM writer.

## Reproduction

Use the [suite build](README.md) and [input hashes and prefix recipe](../../../docs/alignment-phase2.md#reproduction-notes).
The original chr11, RNA and ONT files are complete. HiFi is a record-aligned
prefix. The last two inputs contain the same first million chr11 records.
The BAM prefix was re-encoded from the SAM prefix. It is not an independent
dataset.

Linux x86-64, warm page cache, one process at a time pinned to logical
CPU 8, one worker. One warm-up and five shuffled measured rounds per
combination. The core was not reserved exclusively. BlazeSeq and HTSlib
loaded Pixi libdeflate 1.27. The locked noodles-bam 0.101.0, noodles-sam
0.96.0 and noodles-bgzf 0.55.0 build used libdeflater 1.27.1.

```bash
pixi run alignment-build
LD_LIBRARY_PATH="$PWD/.pixi/envs/default/lib" pixi run alignment-bench \
  chr11.bam hifi.bam ontmod.bam rna.bam hg.sam hg.bam \
  --workers 1 --cpus 8 --workload scan full --seed 67 \
  --warmups 1 --trials 5 --out .pixi/alignment-suite/peers.json
```
