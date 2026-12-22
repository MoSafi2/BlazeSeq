# Dual Xeon BAM reader experiments

[Results by workload](tables.md) · [Raw timings](timings.csv) · [Medians](medians.csv) · [Prior i7 and Xeon study](../README.md)

**B, the dedicated BGZF producer, had the lowest median in 16 of 18 Xeon comparisons.** Both exceptions were ONT at eight cores. The fastest tested B configurations used eight cores for short reads and twelve for ONT. These results favor a bounded producer for a prototype of the view path. They do not establish that it should be the default across machines. The [i7 trials](../README.md) favored the original reader at four cores and for ONT through eight.

## 1. Worker coordination

A reader budget of n gives the current path n−1 background inflaters and one caller. A separate process affinity mask sets the physical CPUs available to those threads. The [fixed-mask experiment](tables.md#fixed-28-core-affinity-varying-reader-budget) held that mask and `MODULAR_NUM_THREADS` at 28 while varying `BamReader(workers=n)`. This also changes the in-flight window, which holds up to 2n members.

| Workflow | Reader budget | Elapsed s | Total CPU s | System CPU s | Voluntary switches |
|---|---:|---:|---:|---:|---:|
| MAPQ | 8 | 4.411 | 25.73 | 1.51 | 262,326 |
| MAPQ | 12 | 4.674 | 36.86 | 1.93 | 271,213 |
| MAPQ | 28 | 4.662 | 40.17 | 3.72 | 370,678 |
| HP1 | 8 | 1.540 | 11.76 | 0.53 | 12,035 |
| HP1 | 12 | 1.479 | 13.33 | 0.71 | 68,252 |
| HP1 | 28 | 1.602 | 22.47 | 1.03 | 82,655 |

Limiting MAPQ to eight on the full machine saves 36% CPU and only 5% elapsed time versus 28. About 12.3 of the 14.4 additional CPU seconds at 28 are in user space. Tightening affinity to the first eight cores as well as limiting the reader gave 3.428 s in the separate placement series. The same worker budget can behave differently depending on where its workers run.

The [external sampler](scheduler.csv) observed ordinary views using Linux per-thread `schedstat` about every 10 ms. For MAPQ, moving from 8 to 12 cores increased total non-caller CPU from 13.00 to 25.77 seconds while those threads made 273,780 and 271,190 switches. Both masks fit one socket. Non-caller runnable delay was 29 and 31 ms in aggregate. The scheduler did not keep these threads queued for seconds, and a count of switches alone misses the increase in service cost. This sample includes runtime helpers, retains the final observed value per thread and can miss the ends of short thread lifetimes.

### Probe effects and frequency

The [full probe](cpu.c) reads the calling thread's CPU clock around job execution, mutex acquisition, condition wait and signal in a disposable copy of `_pool.mojo`. Condition wait CPU includes mutex reacquisition and excludes sleep time. Other worker CPU includes unlock, scheduling logic and instrumentation. [Thread records](threads.csv) and [totals](cpu.csv) are diagnostic. [Local paired controls](control.csv) using the Broadwell builds showed a 17% MAPQ slowdown and 1% HP1 slowdown. On the Xeon, instrumented MAPQ at eight cores took 5.70 seconds versus 3.19 in the external sample. Timing every lock changes the rate at which the pool receives work.

The [sparse hook](sparse.c) samples roughly one job in 64 per thread. It counts every worker wait and every return to an empty queue, excluding shutdown. A worker may wake after another worker has claimed the work. The counter alone cannot distinguish that from a spurious wake. Job CPU covers the member task, including its decoder and checks. The [paired controls](frequency.csv) use the ordinary binary under the same external frequency sampler. [Per-core readings](cores.csv) come from Linux `scaling_cur_freq` at about 95 ms intervals, with the original governor unchanged. Job-weighted MHz averages each CPU's readings weighted by the number of job completions there. The product of job microseconds and MHz is only a cycle proxy. This method cannot resolve the instantaneous clock during an individual inflate call.

### How much of the CPU growth is inside the jobs?

The Xeon used Linux `intel_cpufreq` with `schedutil`. The two clock columns below are different observations. The first is the unmodified reader's mean across allowed CPUs. The second weights the sparse probe's frequency readings by completed jobs per CPU. [Three-trial medians](frequency.medians.csv) were computed independently for every column.

| Workload | Cores | Ordinary MHz | Job-weighted MHz | CPU µs/job | Estimated job CPU s | Worker CPU s | Empty returns / waits | Approx. kcycles/job |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| MAPQ | 8 | 2,458 | 2,448 | 61.0 | 15.45 | 16.41 | 23.7% | 150 |
| MAPQ | 12 | 1,475 | 1,344 | 112.2 | 28.41 | 29.77 | 36.0% | 150 |
| MAPQ | 28 | 1,311 | 1,296 | 125.8 | 31.83 | 36.82 | 46.6% | 163 |
| HP1 | 8 | 2,900 | 3,200 | 153.1 | 10.00 | 9.99 | 8.4% | 490 |
| HP1 | 12 | 2,937 | 3,186 | 154.2 | 10.08 | 10.26 | 16.1% | 494 |
| HP1 | 28 | 1,575 | 1,485 | 348.1 | 22.74 | 23.75 | 37.2% | 518 |

**For MAPQ the largest increase appears inside the jobs.** From eight to twelve cores, sampled job CPU grew by about 13 s as total worker CPU grew by 13.4 s. The cycle proxy barely changed. The numbers are consistent with cores running at lower frequencies when the caller can only feed them intermittently. At 28 cores, estimated work outside jobs grows to roughly 5 CPU s and nearly half of worker wait returns find the queue empty. Both clock behavior and coordination matter. This experiment measured no direct hardware cycles on the Xeon and did not manipulate the governor, so it cannot establish a causal fraction for frequency scaling.

The sparse and ordinary MAPQ wall medians differed by less than 2% at all budgets. HP1 differed by up to 9%. Estimates multiply sampled mean job cost by the actual background job count. Sampling error and clock overhead can put the estimate slightly above the observed total, as for HP1 at eight cores. Interpret the scale of the changes, especially across budgets, rather than small residuals.

## 2. Placement

The [same three paths](../variants.inc) use the same summary handlers and core budgets. A is the ordinary rolling view loop. B assigns one core to BGZF admission and ordered retirement and transfers buffers through a bounded queue to a view reader. C frames batches on one core and hands them to one ordered consumer. B and C both leave p−2 dedicated inflaters. The [bounded exchange](../gate.cpp) has 16 slots. B transfers one member per slot. C groups up to eight batches per slot. Each prototype includes startup, final output and teardown. These paths assume valid inputs and complete traversal.

![Median throughput by core count and path](placement.svg)

| Workload | A at 8 s | B at 8 s | A at 12 s | B at 12 s | A at 28 s | B at 28 s |
|---|---:|---:|---:|---:|---:|---:|
| ATAC flags | 1.908 | 1.540 | 2.233 | 1.606 | 2.450 | 1.630 |
| ATAC fragments | 1.489 | 1.086 | 1.841 | 1.212 | 2.023 | 1.310 |
| RNA MAPQ | 3.428 | 2.414 | 4.052 | 2.418 | 4.932 | 3.117 |
| RNA junctions | 5.400 | 4.005 | 5.595 | 4.031 | 6.565 | 4.718 |
| ONT HP1 | 1.511 | 1.724 | 1.153 | 1.046 | 1.713 | 1.222 |
| ONT yield | 1.485 | 1.808 | 1.121 | 1.020 | 1.680 | 1.206 |

The [full comparison](tables.md#placement-comparison) includes C. At eight cores C reduced junctions from 5.400 to 4.270 s, behind B at 4.005. At 28 cores C took 5.792 s on MAPQ against A at 4.932 and B at 3.117. B leaves the summary and view reader on the same thread, decoupling member production with a bounded handoff. C adds descriptor construction and batches that cross thread boundaries. The timings compare the complete arrangements and cannot assign the entire difference to one operation.

The 8- and 12-core B medians for MAPQ and junctions differ by less than 1%. The main advantage of B is moving work off the serialized caller. Even B slows down when the entire 28-core machine is assigned. Scaling worker count and choosing the handoff point are separate decisions.

## 3. Socket placement

Holding p at 12, the [socket controls](tables.md#socket-comparison-at-12-cores) compare 0–11, 14–25 and 0–5 plus 14–19. The reported split penalty divides the split median by the arithmetic mean of the two compact medians and subtracts one. Threads can move within each mask. No memory binding or per-thread pinning was imposed. These results measure the effect of CPU affinity under the system's normal page placement. They cannot isolate remote memory latency from clock, migration and coherence effects.

| Workload | A split penalty | B split penalty | C split penalty |
|---|---:|---:|---:|
| RNA MAPQ | +11.9% | +27.8% | +26.9% |
| RNA junctions | +11.8% | +15.6% | +21.8% |
| ONT HP1 | +20.3% | +8.6% | +31.7% |

B led on both individual sockets and with the split mask for all three workloads. In particular, B took 2.394 and 2.311 s on each socket for MAPQ, compared with 3.005 s split. Compact placement merits an explicit benchmark setting. Automatically overriding a user's process affinity would need separate API and scheduler design.

## Engineering implications

Keep the current reader as the low-core baseline. Advance B as a view prototype with bounded handoff and explicit tests for cancellation, early break, error propagation, input order and buffer lifetime before considering integration. C offers no consistent advantage in these measurements. Keep the public batch contract independent of that choice.

For the next model revision, replace constant inflation CPU per job with service measured at the proposed concurrency and affinity. A four-core sample cannot identify the onset of a frequency drop. A useful next test would vary the number of members processed per worker wake while keeping the reader budget, queue capacity and compact affinity fixed. Compare throughput, job CPU time, empty returns, frequency and first-record latency together. Existing results do not pick a group size or support changing the system governor.

## Reproduction

The same [input files, checksums and workflow references](../../README.md) as the prior study were used on nextgen, two Xeon E5-2690 v4 sockets with 14 physical cores each. Use the rolling reader at `9632a9ce` plus the uncommitted BGZF changes described in the parent report. The timing builds use Mojo 1.3.0 at `-O3 -g2`, targeting Broadwell. [The runner](run.py) checks every output after timing. It interleaves alternatives within each group using seed 67. The fixed-mask series, placement series and socket series each use three trials. The external scheduler series and detailed trace use one pass each. The sparse series uses three paired trials per case. Small differences can fall inside run variation. Check `spread` in the medians, calculated as max/min minus one. Process resource counters include the timer parent. The full-pass inputs were warmed in the main allocation. No run guarantees cache residency.

From the feature worktree, prepare the parent study's `.pixi/workflows/rolling` directory and set `HTSLIB_PREFIX`. Use a matching Linux Slurm host. The scripts use explicit affinity masks for this hardware. Regeneration replaces the CSVs in this directory.

```bash
set -eo pipefail
a=benchmark/alignments/workflows/scaling/placement
b=.pixi/workflows/scaling/placement
bash "$a/build.sh"
bash "$a/package.sh" > "$b/bundle.tar"
remote=$(python3 -c 'import shlex,sys; print(shlex.quote(sys.stdin.read()))' < "$a/remote.sh")
ssh nextgen1 "bash -c $remote" < "$b/bundle.tar" > "$b/result.tar"
tar -C "$b" -xf "$b/result.tar" placement.tar frequency.tar
tar -C "$b" -xf "$b/placement.tar"
tar -C "$b" -xf "$b/frequency.tar"
(cd "$b"; sha256sum -c results.sha256; sha256sum -c frequency.sha256)
cp "$b"/{timings,threads,scheduler,frequency,cores}.csv "$a/"
python3 -B "$a/analyze.py"
python3 -B "$a/report.py"
python3 -B "$a/freq_report.py"
```

The optional i7 observer control uses `python3 -B "$a/control.py"` after extracting the parent study's Broadwell archive into `.pixi/workflows/scaling/pack`. The original run staged the files incrementally and used two sequential Slurm allocations. The reproduction wrapper bundles those same steps.
