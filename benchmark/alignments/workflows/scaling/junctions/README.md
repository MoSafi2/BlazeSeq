# RNA junctions · caller cost by stage

[Scaling study](../README.md) · [Raw timings](runs.csv) · [Medians and ranges](tables.md) · [Hardware counters](profile.csv) · [Workflow controls](control.csv)

**End-to-end result.** [Making two existing bounds explicit](paths.md#original-workflow-with-both-guards) in a private benchmark copy reduced the ordinary application from 1.641 to 1.235 seconds at eight cores. HTSlib took 1.445 seconds and noodles 1.259 seconds in the same sweep. The public reader and producer are unchanged.

**The largest incremental cost is the CIGAR walk.** In the eight-core staged probe, the BlazeSeq caller spends 279 ms more than noodles adding traversal and 122 ms more adding coordinate access. Map updates account for a further 29 ms difference. The filtered scan already costs 253 ms more. These are differences of cumulative medians for this workload.

![Cumulative caller CPU for 4 and 8 physical cores](stages.svg)

### Eight-core marginal work

Each cell gives caller CPU milliseconds / billions of retired caller instructions. Timings and counters come from separate runs. Instructions include any output change, particularly at the map step. CPU time excludes output.

| Added step | BlazeSeq | HTSlib | noodles |
|---|---:|---:|---:|
| Filtered scan | 1179 / 15.99 | 1188 / 25.59 | 927 / 19.27 |
| Coordinates | 169 / 4.29 | 13 / ~0.00 | 47 / 1.57 |
| CIGAR traversal | 428 / 10.12 | 30 / 1.02 | 149 / 2.60 |
| Extract N intervals | −12 / −0.03 | 11 / 0.08 | −1 / 0.22 |
| Map increments | 106 / 1.45 | 71 / 0.95 | 77 / 1.61 |

Extraction alone was too small to resolve consistently. A robust combined comparison from coordinates to extracted keys gives 416 ms for BlazeSeq, 41 ms for HTSlib and 148 ms for noodles. Stage 5 formatting took another 58, 21 and 12 ms respectively.

### One-pass traversal control

In the optimized stage-5 Mojo executable, disassembly shows separate calls to `AlignmentView.cigar`, `_BamCigar.checked` and `_CigarIter.__next__`. They received 3.95%, 7.44% and 5.08% of 9,449 sampled caller cycles respectively. The loop incurs validation before traversal and out-of-line iteration. The cursor changes both at once, so the difference cannot be assigned solely to validation.

| BlazeSeq probe | Ordinary iteration | Cursor |
|---|---:|---:|
| Stage 2 caller CPU | 1.783 s | 1.580 s |
| Stage 2 instructions | 30.40 B | 26.07 B |
| Stage 5 caller CPU | 1.847 s | 1.652 s |
| Stage 5 instructions | 31.05 B | 27.37 B |
| Stage 5 branch misses | 11.02 M | 10.89 M |

These are separate three-run perf medians. The caller still spends a substantial fraction of its time moving and framing data. In the ordinary probe, `Input.read_into` and `BamReader._next_view` received 25.89% and 19.37% of exclusive cycle samples. In HTSlib, `bam_read1` alone received 55.82%. Absolute shares depend on inlining and on each library's other work.

### Original application controls

Full-file elapsed seconds, medians for the original workflow binaries with no in-process counters. The cursor variant substitutes the one-pass loop. The supervisor uses blocking waits. A preliminary control with timeout polling was discarded because it quantized total time in 50 ms increments.

| P cores | Rolling B | B with cursor | HTSlib | noodles |
|---|---:|---:|---:|---:|
| 4 | 3.044 | 3.016 | 2.698 | 2.159 |
| 8 | 1.651 | 1.506 | 1.450 | 1.257 |

The direct specialized probe at eight cores took 1.922 s including output versus 1.651 s in the existing BlazeSeq application. The two implementations produce identical tables but have different code generation and instrumentation. Use the controls for end-to-end comparisons and the probes for attribution. Do not apply a stage delta to the previous benchmark time.

At four cores the staged BlazeSeq caller used 610 ms more CPU for the direct loop than for filtering, while scan wall time rose from 2.952 to 2.964 s. At eight cores that comparison was 1.215 to 1.855 s. At four cores B has only two dedicated inflaters. The previous scaling study's ordinary reader and this dedicated producer have different worker allocations.

**Follow-up.** The [source, assembly and bounds experiments](paths.md) identify redundant span checks in the field accessors and a second pass over packed operations. Prioritize communicating existing bounds to the compiler while preserving validation and the ordinary loop’s error timing. The map and worker scheduling are unchanged.

## What each pass measures

Input is [ENCODE ENCFF461CDH](https://www.encodeproject.org/files/ENCFF461CDH/), a 2,369,004,089-byte compressed RNA BAM. Each pass reads all 64,428,797 records in file order. All tools reject flags matching `0x904` before application-level field access. The 31,958,718 eligible records contain 50,348,598 logical CIGAR operations. Each stage is a separate compile-time specialization with observable totals.

| Pass | Additional work | Check |
|---|---|---|
| 0 | Scan, read flags and count accepted records | Accepted count |
| 1 | Get reference ID and 0-based start | Sums of IDs and starts |
| 2 | Iterate CIGAR and advance the reference for M, D, N, = and X | Operation count and sum of final positions |
| 3 | For each N, form the reference ID, skip start and exclusive end | 5,900,220 observations and three coordinate sums |
| 4 | Increment a 64-bit count for the three-word key | Exact 184,374-row table after sorting |
| 5 | Run the direct junction loop without the diagnostic totals | Same exact table |

Every run checks the summary and any table against the same expectations outside the timer. The junction checks come from the parent [pysam reference](../../reference.py). The intermediate totals were taken from a BlazeSeq pilot and cross-checked against the other two implementations. The checks are for this file, not a malformed-input test. Each map starts empty. No presizing, deduplication, strand handling or changes to BGZF scheduling.

## Where work happens

- **BlazeSeq** uses the [rolling producer B](../variants.inc) with its 16-buffer exchange, one caller reading `BamReader.next_view()` and `Dict.setdefault`. The [driver](scan.inc) reuses the producer verbatim. [AlignmentView.cigar](../../../../../blazeseq/alignment/record.mojo) resolves logical CIGAR including the potential CG placeholder. [The ordinary iterator](../../../../../blazeseq/bam/fields.mojo) calls `checked()` and [computes CIGAR statistics](../../../../../blazeseq/bam/decode.mojo) before the [packed iterator](../../../../../blazeseq/alignment/fields.mojo) decodes operations again. The cursor checks operations as it goes and checks query length at exhaustion. This benchmark always exhausts it. Early termination has different validation timing.
- **HTSlib 1.25** uses the distributed Bioconda library, reused `bam1_t` and [C++ driver](scan.cpp) with `std::unordered_map` and the parent hash. [bam_read1](https://github.com/samtools/htslib/blob/1.25/sam.c#L867-L885) resolves CG and computes reference and query lengths for nonempty CIGARs before the application filter. Stage 2 adds an application walk over the packed words. HTSlib already paid for its first walk in stage 0.
- **noodles-bam 0.101.0** uses the existing noodles-bgzf 0.55.0 multithreaded reader and a reused record. [read_record](https://docs.rs/crate/noodles-bam/0.101.0/source/src/io/reader/record.rs) reads the body and validates layout. [The Rust driver](scan.rs) uses [Cigar.iter](https://docs.rs/crate/noodles-bam/0.101.0/source/src/record/cigar.rs) with fallible operations and the default Rust HashMap.

## Measurement boundaries

The [runner](run.py) pins each process to four or eight physical i7-13700K P cores. B gets one caller, a producer and p−2 dedicated inflaters. Peer drivers request p BGZF workers inside the same p-core mask as in the dispatch study. This compares fixed CPU budgets with different worker counts. Files stay warm. Three randomized rounds at four cores and five at eight follow one stage-4 warm-up per tool per budget. No single-core timings enter this study.

[Clocks](timer.c) bracket traversal from after header setup through EOF and then table emission to a regular file. Main-thread CPU includes reader work on the caller and excludes time asleep. Process CPU includes workers. Wall time includes overlap. Output time includes map iteration and formatting, with any final runtime buffering covered by total time. The separate process total includes startup and teardown. Marginal costs are differences of cumulative medians. Optimizer changes and noise can make small differences negative. No per-record timers.

[perf runs](profile.py) use eight cores and `--no-inherit` for main-thread user-mode hardware counters across the process lifetime, including startup and formatting. Separate cycle sampling uses a period of 1,000,003. [Symbol counts](samples.csv) are exclusive samples, with inlined code attributed to its containing function. [Controls](control.py) repeat the original multi-workflow drivers with no internal timers and a cursor variant. The [cursor build](cursor.sh) changes only the traversal in each Mojo source. The experiments do not modify library code.

## Reproduce

Use the feature checkout with the same rolling changes on top of `9632a9ce`. Prepare the [parent study](../../README.md) and its rolling directory first. Set HTSLIB_PREFIX and NOODLES_DEPS as in the [dispatch study](../dispatch/README.md). The CPU list and perf events target the i7 machine.

```bash
set -e
s=benchmark/alignments/workflows/scaling
j=$s/junctions
d=.pixi/workflows/scaling/junctions
bash "$s/build_variants.sh"
bash "$j/build.sh"
bash "$j/cursor.sh"
python3 -B "$j/run.py"
python3 -B "$j/profile.py"
python3 -B "$j/samples.py"
python3 -B "$j/control.py"
cp "$d"/{runs,profile,samples,control}.csv "$j/"
python3 -B "$j/analyze.py"
```
