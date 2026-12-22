# Sequential BAM scaling and work placement

[Bounds changes across all six workflows](bounds/README.md) compares public views, batches and producer B with HTSlib and noodles.

[RNA junction cost breakdown](junctions/README.md) separates caller work from elapsed time for BlazeSeq, HTSlib and noodles.

[BGZF dispatch comparison](dispatch/README.md) includes the controlled HTSlib-style and noodles-style prototypes alongside the real libraries.

[Follow-up Xeon experiments](placement/README.md) cover worker CPU, the proposed B and C comparison and socket placement.

These measurements cover the [six selective applications](../README.md) on complete, compressed BAMs. The baseline is the rolling BGZF reader on top of `9632a9ce`. All placement and storage changes live in benchmark builds. The reader and its public API are unchanged by this study.

[Interactive figures and metric tables](scaling.html) · [Local trials](local.csv) · [Xeon trials](xeon.csv) · [Placement trials](variants.csv) · [Model scores](model.csv)

## 1. Scaling

**Local Core i7-13700K.** Views are competitive at four cores. The two ONT scans keep scaling through eight cores. Short-read throughput flattens by six. At eight cores noodles leads all four short-read tasks. Views still lead both ONT tasks.

![Local throughput curves by application](local.svg)

Median elapsed seconds, including startup, file open, header, inflation, traversal, aggregation and table output. The [full table](local.medians.csv) also gives CPU time, peak RSS, counters and within-cell variation.

| Workload | Views 4 | Views 6 | Views 8 | Batches 8 | HTSlib 8 | noodles 8 |
|---|---:|---:|---:|---:|---:|---:|
| ATAC flags | 1.019 | 0.751 | 0.760 | 0.867 | 0.662 | 0.498 |
| ATAC fragments | 1.014 | 0.646 | 0.669 | 0.765 | 0.682 | 0.536 |
| RNA MAPQ | 1.972 | 1.314 | 1.328 | 1.596 | 1.406 | 1.054 |
| RNA junctions | 2.136 | 1.864 | 1.872 | 2.152 | 1.468 | 1.268 |
| ONT HP1 | 1.805 | 1.089 | 0.795 | 0.807 | 1.023 | 0.892 |
| ONT yield | 1.811 | 1.090 | 0.783 | 0.787 | 1.012 | 0.873 |

**Dual Xeon E5-2690 v4.** The shortest elapsed time for BlazeSeq views is at four cores for flags and junctions, eight for fragments and MAPQ, and twelve for ONT. At 28 cores noodles leads every application. [Full Xeon table](xeon.medians.csv).

![Xeon throughput curves by application](xeon.svg)

| Workflow | Best views, cores | Best views s | Views 28 s | Batches 28 s | HTSlib 28 s | noodles 28 s |
|---|---:|---:|---:|---:|---:|---:|
| ATAC flags | 4 | 1.803 | 2.341 | 2.638 | 1.884 | 1.517 |
| ATAC fragments | 8 | 1.529 | 2.037 | 2.305 | 1.952 | 1.507 |
| RNA MAPQ | 8 | 3.231 | 4.852 | 5.706 | 4.080 | 2.892 |
| RNA junctions | 4 | 4.903 | 6.134 | 6.771 | 4.318 | 3.591 |
| ONT HP1 | 12 | 1.155 | 1.520 | 1.850 | 0.949 | 0.874 |
| ONT yield | 12 | 1.099 | 1.634 | 1.741 | 0.922 | 0.780 |

The loss starts within one socket. MAPQ views use 18.42 CPU s at eight cores, 33.48 at twelve and 41.60 at 28. At 28 cores they average 8.58 busy cores. ONT HP1 rises from 11.41 CPU s at twelve cores to 23.58 at 28. Service cost changes with concurrency. A model with constant work per file misses that rise.

[Socket control](topology.csv) held the view budget at 12 and interleaved two compact placements with six cores per socket. ONT HP1 took 1.221 s on socket 0, 1.339 s on socket 1 and 1.565 s split. ATAC flags took 2.133, 2.238 and 2.241 s respectively. The split hurts HP1 even at fixed concurrency. Flags show little difference from socket 1. This test controls CPU placement only. Page locality, clock changes, lock contention and cross-socket traffic remain entangled.

## 2. CPU service and queue behavior

The main short-read limit is the work serialized on the caller. For MAPQ the view loop retires fewer instructions than noodles. Its caller occupies almost a full core for an extra 348 ms. Worker CPU differs by 196 ms across all workers. The other RNA workflow adds CIGAR traversal and aggregation, increasing the caller gap to 626 ms.

Eight local cores, RNA MAPQ. The first four metrics are medians from the baseline sweep. The final two are from a separate [scheduler sample](residency.csv).

| Path | Instructions/record | IPC | CPU s | Busy cores | Caller CPU s | Other threads CPU s |
|---|---:|---:|---:|---:|---:|---:|
| Views | 1,478 | 2.55 | 7.82 | 5.87 | 1.319 | 6.226 |
| Batches | 1,507 | 2.51 | 8.11 | 5.09 | 1.583 | 6.229 |
| HTSlib | 1,615 | 2.50 | 9.07 | 6.44 | 1.278 | 7.641 |
| noodles | 1,512 | 2.72 | 7.06 | 6.69 | 0.971 | 6.031 |

[Instrumented passes](stages.csv) measure elapsed intervals in a disposable build. Worker sleep sums condition waits across workers. Pending means the head had unfinished work at the first retirement check. Queue depth counts only unclaimed jobs at that instant. An in-flight member can also be executing or complete.

| Views | Cores | Pending heads | Caller wait ms | Worker sleep s | Admission ms | Copy ms |
|---|---:|---:|---:|---:|---:|---:|
| RNA MAPQ | 4 | 95,825 / 253,095 | 658 | 0.007 | 250 | 453 |
| RNA MAPQ | 8 | 47 / 253,095 | 4.76 | 3.817 | 353 | 461 |
| RNA junctions | 8 | 18 / 253,095 | 0.42 | 7.230 | 346 | 457 |
| ONT HP1 | 8 | 26,600 / 65,333 | 330 | 0.048 | 235 | 105 |

At eight cores MAPQ had one queued job at 98.3% of retirement checks. ONT HP1 had eight or nine at 70.8% of checks. [All queue histograms](queues.csv). The short-read workers frequently sleep while the caller works through available data. On ONT the caller often waits for inflation. Increasing the queue depth alone would leave the serialized caller work intact.

## 3. Memory and ownership

The RNA BAM expands from 2.37 GB to 16.52 GB. The scalar path copies that entire payload from BGZF output into the reader buffer. Batches transfer `slot.output` into `_Window.data`, then replenish the slot on reuse. For RNA the BGZF reader copied 17,274 initial bytes on the batch path and the framer completed 252,056 spanning records totaling 64.65 MB including length words. These are logical payload counts. They exclude allocator internals and cache-line transfers.

| RNA MAPQ at 8 cores | Retired loads, billions | Retired stores, billions | Peak RSS KiB | KGEN requests | KGEN requested GB |
|---|---:|---:|---:|---:|---:|
| Views | 11.10 | 6.89 | 14,456 | 129 | 0.0027 |
| Batches | 12.25 | 7.24 | 16,252 | 3,352,246 | 21.87 |
| HTSlib | 18.69 | 9.99 | 7,472 | — | — |
| noodles | 15.01 | 8.40 | 32,180 | — | — |

The [KGEN hook](kgen.csv) sees 253,143 requests of 65,536–65,664 bytes for batches, totaling 16.59 GB. The remaining requests include growing `_Window.rows`, split buffers and shared window metadata. The [glibc hook and PMU series](memory.csv) cover different layers. KGEN can bypass glibc. Adding both counts would be misleading. Allocation volume measures cumulative requests. Peak live memory remains much smaller. Direct memory-controller counters failed with `EINVAL`, so DRAM bandwidth and cache-to-cache coherence traffic remain unmeasured.

The instrumented MAPQ batch pass spent 500 ms in admission, 681 ms framing, and 388 ms iterating and aggregating. For junctions those values were 494, 685 and 901 ms. This explains why moving aggregation off the framer has more potential for junctions.

## 4. Where to put the work

Each candidate gets the same physical core budget p. The existing rolling pool can assist on the caller. Counts below describe dedicated background inflaters. Each row represents a complete path.

| Candidate | Inflaters | Ordered work | Application work |
|---|---:|---|---|
| A views | p−1 | Caller admits and retires BGZF, copies to reader, frames | Same caller uses `next_view()` |
| A batches | p−1 | Caller admits and retires BGZF, transfers buffers and frames | Same caller iterates `AlignmentBatch` |
| B | p−2 | Dedicated producer admits and retires BGZF, swaps output into bounded slots | Caller copies, frames and aggregates views |
| C | p−2 | Dedicated ordered batch framer includes BGZF admission and retirement | One consumer iterates retained batches in order |
| D | p−3 | Same as C | Two consumers use local summaries, then reduce |

[Mojo prototypes](variants.inc) use a [bounded exchange](gate.cpp) with 16 slots. B hands off one member per slot. C and D group up to eight batches per slot. An unavailable free slot blocks the producer. D permits unordered processing and needs a mergeable consumer. Costs include the final reduction. The prototype aborts on invalid input and assumes full traversal. Cancellation, arbitrary callbacks, retained user objects and general reader error semantics need a separate design.

Median seconds in a separate interleaved run. Use the A columns here for paired comparisons. The baseline sweep used hardware counters and a separate run order.

| Workflow | Cores | A views | A batches | B | C | D |
|---|---:|---:|---:|---:|---:|---:|
| ATAC flags | 8 | 0.760 | 0.868 | 0.616 | **0.587** | 0.608 |
| ATAC fragments | 8 | 0.670 | 0.763 | **0.525** | 0.593 | 0.609 |
| RNA MAPQ | 8 | 1.327 | 1.593 | **1.109** | 1.436 | 1.415 |
| RNA junctions | 6 | 1.870 | 2.146 | 1.777 | **1.648** | 2.031 |
| RNA junctions | 8 | 1.868 | 2.150 | 1.628 | 1.515 | **1.488** |
| ONT HP1 | 8 | **0.785** | 0.791 | 0.910 | 0.908 | 1.082 |
| ONT yield | 8 | **0.782** | 0.783 | 0.909 | 0.907 | 1.084 |

All four-core workloads favor A. At eight cores B cuts MAPQ elapsed time by 16% and fragments by 22% relative to A views. Two consumers shave only 27 ms off C for junctions. D also requires a reduction and sacrifices an inflation worker. These results concern this particular exchange and grouping strategy. They do not establish an optimum queue capacity.

### Descriptor growth experiment

A [temporary build](build_reserve.sh) reserves the previous window's row count plus one eighth before framing. It retains the same ownership, bounds checks, slot handoff and consumer. This tests the combined cost of allocation, resizing and moving descriptors. The [allocation probe](reserve.alloc.csv) ran separately from the [paired timing passes](reserve.csv).

| 8 cores | Batch requests before → after | A batches s | C s | B control s |
|---|---:|---:|---:|---:|
| ATAC flags | 1,120,062 → 280,137 | 0.863 → 0.850 | 0.584 → 0.550 | 0.615 |
| ATAC fragments | 1,120,062 → 280,137 | 0.766 → 0.750 | 0.589 → 0.552 | 0.539 |
| RNA MAPQ | 3,352,246 → 1,266,451 | 1.586 → 1.559 | 1.431 → 1.384 | 1.104 |
| RNA junctions | 3,352,347 → 1,266,552 | 2.147 → 2.119 | 1.523 → 1.479 | 1.631 |

For fragments C recovers 36.5 ms of its 50.0 ms median gap to B in this follow-up. B varied from 524 to 620 ms, so the remaining difference is uncertain. C also improves on the two RNA tasks. For ordinary batches, the short-read improvements are only 1–2%. On ONT the timing differences are within run variation. The remaining block replacement costs deserve separate measurement before introducing a recycling scheme.

## 5. Work distribution

**Placement.** The [model](model.py) uses only [four-core baseline parameters](parameters.csv) from the i7 for each application. I is aggregate inflation service averaged across both traversals. E is their mean final emission interval. V and W are view and batch caller CPU after subtracting E and any caller assistance. R is view admission and S is batch iteration plus aggregation. Units are seconds of service for one whole input. Rank the following scores from smallest to largest, breaking ties in table order.

```text
A views     max(V,             I/(p−1)) + E
A batches   max(W,             I/(p−1)) + E
B           max(R, V−R,        I/(p−2)) + E
C           max(W−S, S,        I/(p−2)) + E
D           max(W−S, S/2,      I/(p−3)) + E
```

This is a steady-state approximation. It assumes overlap across stages, balanced inflaters and negligible handoff and reduction overhead. B uses admission as a proxy for producer work. C and D assume framing and iteration retain their original costs on different cores. Each assumption can fail. The scores are useful for ranking candidates. They understate elapsed time when work moves across cores.

For example, MAPQ gives I = 5.805, V = 1.325, R = 0.250. At four cores B would leave two inflaters, giving a 2.903 s capacity term against 1.935 for A. At eight cores the B score falls to 1.075 s, below A at 1.325. The observed medians were 1.109 and 1.327 s.

Across the twelve six- and eight-core cases the selection came within 5% of the fastest measured placement **11 times**. Always using views did so **7 times**. Worst relative loss was 13.0% for the model and 29.6% for views. For eight-core fragments C scored 0.498 s and took 0.593 s. B scored 0.538 s and took 0.525 s. These are held-out core counts on the same applications and files. No unseen input or Xeon placement validation is implied.

**Core budget.** A second, simpler rule uses [local](residency.csv) or [Xeon](xeon.residency.csv) four-core scheduler samples for the current rolling path. With caller CPU c and combined worker CPU w, solve c = w/(p−1). Choose the first tested budget at or above 1 + w/c, capped at the maximum available. [Calculation](budget.py) · [All predictions and relative losses](budget.csv).

| Host | Within 5% of fastest budget | Worst loss | Always using maximum cores within 5% |
|---|---:|---:|---:|
| i7 | 11/12 | 5.9% | 12/12 |
| Xeon | 8/12 | 31.4% | 0/12 |

On the Xeon this identified the best tested budget for every short-read case. All four ONT cases chose eight instead of twelve cores and took 22–31% longer. The four-core HP1 view caller used 2.322 CPU seconds, already twice the elapsed time for the entire twelve-core run. A constant caller cost cannot fit both observations. This rule therefore needs a second measurement before it can reliably cap worker counts. Both formulas use full-file samples. Neither establishes that a short prefix is representative.

## Recommendation

1. Keep A as the reference path. Preserve the rolling queue and bounded admission. The four-core results give no reason to dedicate another thread by default.
2. Prioritize a compact, single-socket comparison of B and C on the Xeon. Include per-thread CPU at 4, 8 and 12 and measure queue wakeups per member. The local crossover alone cannot justify shipping a placement policy on both machines.
3. For that experiment, test B for cheap view consumers and C for expensive ordered consumers. Keep descriptor reservation as a separate variable. D has little incremental benefit on these applications and requires a mergeable consumer. Defer a general parallel reduction API and automatic budget selection.

## Protocol and reproduction

- Three complete files, 5.69 GB compressed in total. ENCODE ATAC ENCFF852RRY has 30,130,250 records, ENCODE RNA ENCFF461CDH has 64,428,797 and ONT NA07348 has 678,277. [Source URLs and SHA-256](../fetch.sh). Every pass compared its sorted output with the independent [samtools and pysam references](../reference.py). Sorting and verification are outside the timer.
- Same [drivers and versions](../README.md) on both hosts. Stock HTSlib 1.25, noodles-bam 0.101.0 with libdeflate and Mojo 1.3.0 at `-O3 -g2`. The Xeon Mojo driver targets Broadwell after the native i7 build hit an unsupported GFNI instruction during warm-up. No failed run enters the measurements. The remote package uses the same HTSlib and noodles executables with bundled dynamic libraries. Compare readers within a host.
- The [runner](sweep.py) pins every process and its helpers to the same set of p physical cores. The HTSlib and noodles drivers each request p decompression workers and may have additional caller and I/O threads. BlazeSeq gets `workers=p` including the caller. This controls CPU availability, with different runnable thread counts. Local affinity uses prefixes of 8,6,10,12,2,4,14,0 on P cores. Xeon affinity uses cores 0 through p−1. No SMT siblings share the budget. The main Xeon sweep used a 28-CPU Slurm allocation, nice 10. Automatic NUMA page placement and CPU frequency were left to the system.
- One four-core warm-up per application and implementation, then three randomized rounds per point with seed 67. Files were warmed, with no forced cache eviction or cache residency guarantee. Medians use three observations. `spread` is max/min minus one. `busy` is the median of process CPU seconds divided by elapsed time. Small differences warrant caution. These are end-to-end applications with implementation-specific validation, hashing and output formatting.
- Local user-space PMU counters include the timer and child, with at least 99% event coverage. Xeon `perf_event_paranoid=4` denied user counters inside Slurm. Blank values are unavailable. Scheduler samples read Linux per-thread `schedstat` every 3 ms, retaining the last observation per thread. Sampling can miss short-lived threads or the end of a run. Output goes to a file in that series. The observed thread count includes idle runtime threads.
- Timing probes and allocation hooks ran separately from baseline measurements. Stage timers overlap. Retirement includes waiting and assistance, and CPU service differs from elapsed intervals. The scalar path samples one in 1,024 rows, including clock cost. Never extrapolate those samples to total wall time. The instrumented pool records one queue observation per wait call, including cleanup. Cumulative sizes use decimal GB.

Start from the [parent build and reference instructions](../README.md) in the feature worktree. Run the following on matching hardware, changing affinity lists for other machines. These commands overwrite result files, so use a separate results checkout for a new study.

```bash
w=benchmark/alignments/workflows
s=$w/scaling
x=.pixi/workflows
mkdir -p "$x/rolling" "$x/scaling"
cp -l "$x"/{blaze,hts,noodles,measure} "$x/rolling/"
ln -s "$PWD/$x/"*.bam "$PWD/$x/"*.ref "$x/rolling/"
unset MODULAR_THREAD_BUSY_WAIT_US
python3 -B "$s/sweep.py" "$x/rolling" "$s/local.csv"
bash "$s/build_probe.sh"
python3 -B "$s/run_probe.py"
taskset -c 18 python3 -B "$s/residency.py"
python3 -B "$s/memory.py"
python3 -B "$s/kgen.py"
python3 -B "$s/model.py" --calibration
bash "$s/build_variants.sh"
python3 -B "$s/variants.py"
python3 -B "$s/model.py"
bash "$s/build_reserve.sh"
python3 -B "$s/reserve.py"
```

For a matching two-socket Broadwell host with Slurm, set `HTSLIB_PREFIX` to the same stock installation used to build the driver. [Packaging](package.sh) sends binaries, shared libraries and references. [The remote script](nextgen.sh) downloads and verifies the public BAMs and removes its temporary directory on exit. The original run used a separate allocation for the scheduler and socket probes.

```bash
set -eo pipefail
remote=$(python3 -c 'import shlex,sys; print(shlex.quote(sys.stdin.read()))' < "$s/nextgen.sh")
bash "$s/package.sh" | ssh nextgen1 "bash -c $remote" > "$x/scaling/xeon.tar"
tar -C "$s" -xf "$x/scaling/xeon.tar" xeon.csv xeon.residency.csv topology.csv
python3 -B "$s/check.py"
python3 -B "$s/summary.py" "$s/local.csv" "$s/xeon.csv"
python3 -B "$s/budget.py"
python3 -B "$s/figures.py"
```
