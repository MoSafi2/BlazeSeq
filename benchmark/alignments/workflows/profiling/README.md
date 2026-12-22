# Four-core profiles of selective BAM workflows

BlazeSeq `9632a9ce` · Mojo 1.3.0 (421b1046) · `-O3 -g2` · Linux perf 7.0.14 · i7-13700K · CPUs 8,6,10,12

**The dominant extra instruction stream is timed polling in the Mojo runtime's worker threads.** Disabling timed busy waiting for just the benchmark process closes the instruction gap. An elapsed-time gap persists when the two paths retire similar instruction counts.

[Hardware counters](counters.csv) · [Exclusive samples](samples.csv) · [Default thread observations](threads.csv) · [Zero-wait thread observations](threads-zero.csv) · [Inputs and output checks](../README.md)

These measurements describe the previous grouped reader. See the [rolling results](../README.md) for the replacement.

## Controlled comparison

Paired runs on four cores. Instructions in billions and elapsed seconds. Each cell shows **default → zero**. Three trials per setting for MAPQ (median), one per setting for each other workflow.

| Workload | Views instructions | Batches instructions | Views seconds | Batches seconds |
|---|---:|---:|---:|---:|
| flags | 94.77 → 45.42 | 46.20 → 46.18 | 2.886 → 2.203 | 1.012 → 1.009 |
| fragments | 88.10 → 39.42 | 40.10 → 40.08 | 2.893 → 2.068 | 1.019 → 1.013 |
| mapq | 221.29 → 95.92 | 97.01 → 96.98 | 6.557 → 4.098 | 1.961 → 1.981 |
| junctions | 240.37 → 109.44 | 110.58 → 110.57 | 6.743 → 4.629 | 2.290 → 2.310 |
| hp1 | 93.87 → 59.80 | 59.21 → 59.19 | 3.088 → 2.569 | 1.808 → 1.802 |
| yield | 92.97 → 59.35 | 58.77 → 58.75 | 3.017 → 2.935 | 1.804 → 1.814 |

On RNA MAPQ the views intervention removes 125.37 billion instructions and about 10.24 CPU-seconds. With timed polling disabled the two paths retire almost the same instruction count. The wall time of views falls by 37.5%, yet remains about 2.07× the batch time. The separate default counter series measured 222.57 billion instructions for views and 97.01 billion for batches. Branch misses were 502 and 500 million respectively.

The `stat1–3` runs in the CSV measure the binary directly. The paired `default` and `zero` runs measure the same driver through the same [timing parent](../../suite/measure.c) under perf stat. Use the paired rows for the intervention. They differ only in the environment variable `MODULAR_THREAD_BUSY_WAIT_US` (unset or 0). The setting applies only to child processes in this experiment. No library or project default changed.

## Where the instructions came from

1. [BgzfReader._batch](https://github.com/MoSafi2/BlazeSeq/blob/9632a9ce/blazeseq/io/bgzf.mojo#L328) admits up to 16 compressed members at four workers and calls `parallelize` at line 359. That call joins before the caller drains the group. The next group cannot enter inflation while the caller parses this one.
2. On worker stacks, the clock path is `libKGENCompilerRTShared.so → std::chrono::system_clock::now → clock_gettime → vDSO`. The useful work on those same threads takes a separate path through `libMDriver → _run_cpu_range_function → _Slot.inflate → libdeflate_gzip_decompress_ex`. The runtime binary lacks local function names. The poll label in the graphs is an annotation from disassembly.
3. [Encoded batches](https://github.com/MoSafi2/BlazeSeq/blob/9632a9ce/blazeseq/bam/batch.mojo#L368) admit up to eight members, retire in order and [wait for the head](https://github.com/MoSafi2/BlazeSeq/blob/9632a9ce/blazeseq/io/_pool.mojo#L209). Three background pool threads and an assisting caller can overlap inflation and traversal. The caller frames, scans bounds, builds window descriptors and consumes rows. Both drivers run the same `Summary.add`.
4. There is also real caller work in [BgzfReader.read_into](https://github.com/MoSafi2/BlazeSeq/blob/9632a9ce/blazeseq/io/bgzf.mojo#L406), copying inflated data through `dst.extend → unsafe_init_copy_from → unsafe_memcpy → _memcpy_impl`. Batches instead pay for [window framing](https://github.com/MoSafi2/BlazeSeq/blob/9632a9ce/blazeseq/bam/batch.mojo#L102) and [row reconstruction](https://github.com/MoSafi2/BlazeSeq/blob/9632a9ce/blazeseq/bam/batch.mojo#L54). Neither path calls full record materialization here.

### Matching the worker stack to assembly

Runtime build ID `87f27a5ad7a24783b3df84d3a0c4e48d`. The executable segment has a +0x1000 virtual-address adjustment. A perf call-chain offset of `0x2675a` corresponds to the call ending at `0x2775b`. The following addresses are ELF virtual addresses. Recheck them when the runtime changes.

```text
0x27720  cmp   $0x3f,%r13         initial short polling phase
0x27740  call  system_clock::now  establish deadline
0x27756  call  system_clock::now  repeated time check
0x27764  cmp   -0xa8(%rbp),%rax   expired?
0x2776b  jl    0x2778f            check for work
0x27a2e  je    0x27720            loop back
```

RNA MAPQ cycle samples, exclusive categories. The first two rows require either a return address inside the loop or a leaf in the annotated range. Unlinked clock and vDSO leaves are kept separate because their parent cannot be established.

| Sample location | Views default | Views zero | Batches default |
|---|---:|---:|---:|
| poll clock | 41.62% | 0.00% | 0.00% |
| poll loop | 13.89% | 1.89% | 0.00% |
| clock unlinked | 3.99% | 0.03% | 0.00% |
| libdeflate | 33.41% | 81.49% | 79.64% |
| inflated copy | 2.79% | 6.75% | 0.00% |
| bounds scan | 0.48% | 1.08% | 1.79% |
| batch framing | 0.00% | 0.00% | 6.59% |
| batch row | 0.00% | 0.00% | 1.84% |
| consumer | 1.12% | 2.00% | 2.15% |


## Interpreting wall time

An independent RNA MAPQ pass with timed polling disabled showed **1.29 caller CPU-seconds and 6.10 worker CPU-seconds** for views versus **1.58 and 5.89** for batches. Elapsed times were 4.09 and 2.00 s. The caller was sleeping in 867 of 1,272 observations for views and 119 of 609 for batches. The view caller uses less CPU and waits more. The source shows a join followed by serial drain, consistent with the residual difference. With the default policy, worker time on views rose to 16.25 CPU-seconds while caller time stayed at 1.26.

The thread observer reads `/proc/<pid>/task/*/schedstat` and caller state about every 3 ms from CPU 18, outside the four benchmark cores. Thread counts include runtime threads seen at any time, including header startup. The totals approximate CPU residency. A sleeping sample cannot identify the precise blocking site. The measured wall-time effect of changing the wait policy includes any downstream scheduling effects. These measurements do not separate the wall cost of each group barrier, buffer copy, wake-up or scheduling delay.

## Measurement limits and reproduction

Perf counted user-mode P-core events including all child threads. Independent runs recorded precise retired-instruction and cycle samples with 8 KiB DWARF stacks. The host allows 1,000 samples/s with a 1 kHz scheduler tick. Perf throttled sampling after overflows even at the reduced rate. The report discards the higher-rate pilot. Widths in each graph are observed sample fractions within that recording. They are unsuitable for absolute counts or cross-graph subtraction. Use the unthrottled counting runs for quantities. Incomplete clock stacks remain a separate category. Inlining and optimized source attribution can move samples across neighboring lines.

Run from the feature checkout after [preparing the BAMs, reference tables and timing parent](../README.md). Use a fresh profiling directory for each build. `flamegraph.pl` is Brendan Gregg's [FlameGraph](https://github.com/brendangregg/FlameGraph) renderer. Open the generated index in a browser to zoom or search within each SVG.

```bash
out=benchmark/alignments/workflows/profiling
p=.pixi/workflows/perf4
unset MODULAR_THREAD_BUSY_WAIT_US
bash "$out/capture.sh"
taskset -c 18 python3 "$out/threads.py"
bash "$out/control.sh"
bash "$out/zero.sh"
python3 "$out/stacks.py" "$p"/*.clean.data
curl -fsSL https://raw.githubusercontent.com/brendangregg/FlameGraph/master/flamegraph.pl -o "$p/flamegraph.pl"
echo "088f82e6848a4f12a56e1e8e8170ee6761fccf12e5615cd64630f6b087c99ea7  $p/flamegraph.pl" | sha256sum -c -
python3 "$out/report.py"
# Open .pixi/workflows/perf4/graphs/index.html
```


## Follow-up · rolling BGZF

The replacement uses the bounded pthread pool for both traversals. The [new counter run](rolling.csv) measured each traversal once on each workflow at four cores, with the runtime wait setting unset. The previous direct counter series was three trials per cell. RNA MAPQ views fell from 222.57 to 95.15 billion instructions. Batches went from 97.01 to 96.99 billion. The new MAPQ cycle recordings contained no samples in the annotated KGEN polling loop or clock_gettime (3,480 view and 3,556 batch samples). The same sampling caveats apply. The [paired wall timings](../README.md) are independent of perf.

To repeat, use the rolling build with the same references and the verified renderer above. Run `bash "$out/rolling.sh" .pixi/workflows` after compiling the driver at `-O3 -g2`. The two SVGs and the per-workflow counter logs are written beside the driver.
