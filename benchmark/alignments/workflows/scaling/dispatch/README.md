# BGZF dispatch granularity and ordered delivery

[Parent study](../placement/README.md) · [Local medians](i7.medians.csv) · [Xeon medians](xeon.medians.csv) · [All configurations](dispatch.html)

**Keep the rolling producer as the baseline.** With enough slots, grouping four BGZF members reduces worker waits and often saves CPU. Wall time depends on the work done by the caller. A blanket switch to larger jobs or caller-side ordering would regress some of these workloads. The experiment changes only benchmark code.

[Full tables](tables.md) · [Interactive comparison](dispatch.html) · [Architecture](architecture.svg) · [Throughput figure](dispatch.svg)

## Architecture under test

The comparison separates two decisions. Who hands data to the record reader? How many members does a worker claim at once? The real HTSlib and noodles paths are included alongside controlled changes to the BlazeSeq pipeline.

![Thread ownership and ordered delivery](architecture.svg)

| Implementation | Producer | Unit assigned | Completion and backpressure |
|---|---|---|---|
| Previous B | Reads and orders | One member | Rolling Mojo pool and a bounded 16-buffer exchange to the caller |
| B and W | Reads and orders | 1, 2, 4 or 8 members | Publishes each member as soon as it finishes, then the producer swaps ordered output into the same exchange |
| P1 and P4 | Reads only | 1 or 4 members | Caller takes ready members in order and returns each slot after copying the payload |
| P128 and P128L | Reads only | Complete members fitting 128 KiB compressed | Worker publishes the group together, caller retires the members in order |
| HTSlib 1.25 | BGZF I/O thread | One member | Thread pool returns results to the caller by serial number, recycles job storage |
| noodles-bgzf 0.55.0 | BGZF I/O thread | Complete frames in a 128 KiB compressed buffer | Reorders completed batches by ID and recycles batch storage |

The [benchmark implementation](dispatch.inc) reuses the Mojo BGZF frame reader, `_Slot.run()`, libdeflate and BAM view loop. The [bounded queue](dispatch.cpp) is shared by B, W and P. Producer ownership ends at publication. The worker exclusively owns each assigned slot through decompression. A slot remains charged until ordered release. Queue waits use condition variables. This isolates grouping within each family. Compare B1 with previous B to see how changing the pool itself affects results. The prototype has long-running dedicated workers and no caller assistance. It assumes verified nonempty files, complete traversal and fail-fast errors. It is not a production replacement.

**Source checks.** In [HTSlib bgzf.c](https://github.com/samtools/htslib/blob/1.25/bgzf.c), `bgzf_mt_reader` dispatches `bgzf_decode_func` once per member and `bgzf_read_block` waits for the next result. The default `qsize` is twice the worker count. [thread_pool.c](https://github.com/samtools/htslib/blob/1.25/thread_pool.c) limits input and output separately and orders results by serial. The [C++ driver](../../hts.cpp) reuses one `bam1_t`.

In [noodles multithreaded_reader.rs](https://docs.rs/crate/noodles-bgzf/0.55.0/source/src/io/multithreaded_reader.rs), `read_batch` fills a 128 KiB compressed buffer, keeping the incomplete suffix for the next read. `Job::Inflate` processes its frame list. The [worker pool](https://docs.rs/crate/noodles-bgzf/0.55.0/source/src/io/thread_pool.rs) uses an unbounded job channel, with admission limited by recycled batches and a bounded completion channel sized at twice the worker count. The [Rust driver](../../noodles.rs) reuses one `bam::Record`.

P1 and P128L mirror the peers' assignment and retirement choices. Their queue and storage still belong to the BlazeSeq experiment. P128L copies into member slots, reserves slots incrementally, and releases individual members after grouped publication. noodles recycles a compressed buffer and its vector of output blocks as a unit. The actual libraries also differ in validation, buffering, field access and aggregation.

### Window sizes

Let p be the total number of physical cores available to the process. All new Mojo paths get one reader thread, one caller and p−2 dedicated inflaters.

| Label | Member slots | Assignment |
|---|---:|---|
| B1, B2, B4, B8 | 2(p−1) | Original capacity, fixed group size in suffix |
| W1, W2, W4, W8 | 8(p−2) | Room for one eight-member group per inflater |
| P1, P4 | 8(p−2) | Same worker window as W, caller retires |
| P128 | 8(p−2) | Byte-limited groups |
| P128L | 32(p−2) | Same byte limit with additional slot headroom |
| hts, noodles | Library defaults | p requested inflaters, same p-core affinity mask |
| hts-matched, noodles-matched | Library defaults | p−2 requested inflaters, same p-core affinity mask |

B and W additionally retain the 16-buffer output exchange. P releases directly to the producer. Fixed-count runs hold member capacity constant **within** a family, including compressed input and inflated output. Changing capacity affects memory use, prefetch distance and latency together. For B and W, a full group is reserved before submission. The last group may be partial. At eight cores, B8 can reserve only one complete group at a time in 14 slots. W8 can reserve six in 48 slots. No iteration-wide barrier was added.

## Findings

900 full-file timings, 1,020 first-record measurements and 88 diagnostic passes across three BAMs and six workflows. All timed full-file and diagnostic results matched the reference outputs. Median three-run range divided by minimum time was 0.85% on i7 and 5.42% on Xeon. Small differences are descriptive.

![Throughput relative to the original rolling producer](dispatch.svg)

### Capacity and dispatch interact

RNA MAPQ, median seconds. B and W differ only in slot capacity at the same job size. W4 and P4 have the same worker window and different paths for delivery to the BAM reader.

| Machine | Previous B | B1 | B4 | W1 | W4 | P1 | P4 | P128 | P128L | HTSlib | noodles |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| i7 8 | 1.104 | 1.109 | 1.647 | 1.097 | 1.103 | 1.165 | 1.087 | 2.295 | 1.070 | 1.384 | 1.055 |
| Xeon 8 | 2.426 | 2.431 | 9.323 | 2.391 | 2.216 | 2.636 | 2.261 | 12.318 | 2.355 | 3.596 | 2.245 |
| Xeon 12 | 2.389 | 2.400 | 6.333 | 2.314 | 2.289 | 3.225 | 2.771 | 6.850 | 2.881 | 3.664 | 2.527 |
| Xeon 28 | 3.119 | 3.132 | 3.129 | 2.880 | 2.958 | 5.245 | 3.540 | 3.468 | 3.946 | 4.081 | 3.021 |

- **Insufficient work in flight.** At eight cores, 14 slots hold three complete four-member jobs for six inflaters. At 48 slots, twelve jobs fit. A useful sizing check is `slots ≥ job_width × inflaters` to admit one full job per worker at once. This leaves no allowance for out-of-order results, partial input or a stalled consumer. A compressed byte limit gives variable group sizes. P128L averaged 13.4 members per job on RNA versus 3.3 on ONT.
- **Worker waits and CPU.** On i7 MAPQ, W1 to W4 cut condition waits from 80,560 to 27,938 and CPU from 7.62 to 7.40 seconds. Estimated inflate CPU stayed around 5.9 seconds. Wall time hardly moved. On 28 Xeon cores, W1 to W4 reduced waits from 252,543 to 63,271 and CPU from 40.39 to 34.54 seconds. With caller ordering, P1 to P4 also reduced elapsed time by 33%.
- **Frequency confounds attribution.** On eight Xeon cores, B4 and W4 MAPQ diagnostic runs reported 1.28 and 3.15 GHz across the mask. Estimated inflate CPU was 27.94 and 11.82 seconds respectively. The i7 stayed near 5.30 GHz and still showed a narrow-window penalty. The measured clock includes idle cores. These observations cannot separate governor response, idle time and synchronization cost.

### What the peer comparison explains

- **Ordering.** At 12 Xeon cores W4 took 3.732 s on junctions, P4 4.390 s, HTSlib 3.867 s and noodles 3.182 s. The noodles-style P128L path took 4.101 s. Assignment and retirement alone do not explain the gap. At 28 cores P4 beat W4 on ONT HP1 (0.892 vs 1.000 s) and lost on MAPQ (3.540 vs 2.958 s). W4 includes a separate output exchange, so this measures the delivery path as a whole.
- **Thread counts.** At 12 cores with ten requested inflaters in all libraries, MAPQ took 2.289 s for W4, 3.586 s for HTSlib and 2.414 s for noodles. The corresponding 12-inflater peer figures are in the table above. At eight Xeon cores noodles with six inflaters took 2.183 s, close to W4 at 2.216 s.
- **Memory and startup.** At 28 cores on MAPQ, P128L used 95.8 MiB peak RSS and needed 43.04 ms to return the first row. P4 used 34.6 MiB and 12.43 ms, noodles 93.6 MiB and 4.09 ms, HTSlib 11.8 MiB and 1.56 ms. The prototype reserves storage differently from noodles. Its latency cannot be inferred from job size alone.
- **Scaling.** W4 MAPQ slowed from 2.216 to 2.958 s between 8 and 28 Xeon cores while HP1 improved from 1.747 to 1.000 s. The larger mask crosses sockets. The data support keeping worker count separate from the core limit. They do not establish an optimal worker count.

**Next controlled comparison.** Hold the reader, window and affinity fixed. Compare draining views, visiting CIGAR operations, extracting junction keys and aggregating identical keys as separate incremental workloads. The persistent junction gap makes this more informative than another queue-size sweep.

## Measurement protocol

- [Full-file runner](run.py) uses the [same public BAMs and checked application outputs](../../README.md), CPU masks and pinned releases as the [scaling sweep](../README.md). Local Core i7-13700K uses eight physical P cores. Dual Xeon E5-2690 v4 uses 8, 12 and 28 physical cores with prefix affinity. The 28-core mask spans two sockets. No SMT siblings share the mask.
- Three randomized rounds per point, seed 67. One warm-up on each file with a subset of drivers. Every full pass hashes the sorted output against the independent reference after timing. The timer includes startup, input, aggregation, output and teardown. No cache eviction or CPU governor changes. Wall time and process CPU are seconds, peak RSS is KiB. Spread is max/min minus one. For three representative tasks, flags, MAPQ and HP1, the full matrix covers all 17 plans. Fragments, junctions and yield use eight preselected plans.
- [Open-to-first-record](latency.py) runs five additional short processes per point after a warm-up, for one task per file. A monotonic clock starts before reader setup and open and stops at return of the first alignment. Runtime process startup, application work after the first row and teardown are excluded. The supervisor ends the short process after the marker. [Timed peer sources](peers.py) are generated from the same drivers. Full-file timings use uninterrupted loops and the original peer binaries. The [i7 pilot](observer.csv) records the effects of separating the first record in the traversal. This series preceded the clean runs, including brief build activity on separate E cores. It does not enter the headline medians.
- `waits` counts condition waits for input jobs across inflaters. `empty` counts returns that find no job available before shutdown. `head_waits` counts waits for an ordered output slot. These counts differ from OS context switches, groups dispatched and active workers. A worker can dequeue multiple jobs without sleeping.
- [Diagnostic passes](profile.py) sample Linux scheduler CPU service at 10 ms and report mean `scaling_cur_freq` across the allowed CPUs about every 95 ms. The latter is a frequency proxy. The [sparse hook](../placement/sparse.c) measures worker lifetime CPU and roughly one in 64 individual member decode calls, independent of grouping. Estimated decode CPU multiplies sample mean by total members. The peer binaries have no internal decoder hooks. Their non-caller CPU includes I/O and helpers. Each diagnostic point has one pass, so interpret only large changes. Timing probes never enter primary medians.

## Reproduction

Prepare the parent study's `.pixi/workflows/rolling` directory, stock `HTSLIB_PREFIX` and matching Cargo release dependencies (`NOODLES_DEPS`). Use the same feature worktree and rolling changes. The scripts use the stated topology, Mojo 1.3.0 at `-O3 -g2`, GCC and Rust. Re-running replaces CSV files. The original runs staged files incrementally. The wrapper below assembles the same binaries in a single archive.

```bash
set -eo pipefail
g=benchmark/alignments/workflows/scaling/dispatch
u=.pixi/workflows/scaling/dispatch
bash "$g/prepare.sh" native
(cd "$u/native"; python3 -B run.py i7 --combined; python3 -B run.py i7; python3 -B latency.py i7; python3 -B profile.py i7)
cp "$u/native/"i7*.csv "$g/"
bash "$g/prepare.sh" broadwell
remote=$(python3 -c 'import shlex,sys; print(shlex.quote(sys.stdin.read()))' < "$g/remote.sh")
ssh nextgen1 "bash -c $remote" < "$u/parent.tar" > "$u/results.tar"
tar -C "$u" -xf "$u/results.tar"
(cd "$u"; sha256sum -c results.sha256)
cp "$u/"xeon*.csv "$g/"
python3 -B "$g/analyze.py"
python3 -B "$g/figures.py"
python3 -B "$g/tables.py"
```
