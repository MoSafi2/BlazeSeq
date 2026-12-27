# Double-buffered BAM output

On one million records with 16 workers per stage, the longer repeat measured **1.11× throughput for a full rewrite** and **1.04× for GC filtering** relative to the synchronous GPU pipeline. The filter result varied between runs. Keep the synchronous API when immediate error reporting or pinned memory usage matters more than a small potential gain.

## Twenty paired trials at 16 workers

Times include opening input and output, CPU BGZF decode, BAM framing, bounded upload, device work, download, CPU validation, level 6 compression and final BAM close. Both paths use the same GPU reader. These are elapsed milliseconds measured on an RTX 4070 and i7-13700K with Mojo 1.3.0.

| HG task | Synchronous median | Double median | Sync / double | Double faster | Median paired saving |
|---|---:|---:|---:|---:|---:|
| Rewrite 1,000,000 rows | 320.56 | 289.67 | 1.107× | 16/20 | 19.24 ms |
| GC ≥ 50%, write 284,680 rows | 121.75 | 116.82 | 1.042× | 16/20 | 3.77 ms |

The speed ratio uses separate medians. The paired saving first subtracts the two times in each trial and then takes the median difference.

## Initial sweep

Each cell gives synchronous / double-buffered median milliseconds from five pairs. Reader and writer each use the indicated worker setting. Both workloads were repeated at 16 workers because the HG filter times varied substantially. The initial filter median favored synchronous output at 16 workers, while the longer repeat favored double buffering.

| Input and workload | 1 worker | 4 workers | 8 workers | 16 workers |
|---|---:|---:|---:|---:|
| HG rewrite | 2376.17 / 2352.38 | 783.86 / 753.91 | 397.14 / 351.51 | 309.60 / 273.82 |
| HG GC ≥ 50% | 900.37 / 894.89 | 298.99 / 295.88 | 163.09 / 151.58 | 124.48 / 145.94 |
| Synthetic rewrite | 134.61 / 133.35 | 47.51 / 46.25 | 27.92 / 29.37 | 23.43 / 21.17 |
| Synthetic GC ≥ 50% | 79.72 / 79.35 | 29.74 / 28.96 | 17.36 / 18.93 | 16.75 / 16.42 |

## What changes

The original synchronous control waited for each transfer before writing the batch. These historical measurements predate [automatic asynchronous downloads](async.md). In double-buffered mode the host submits both active prefixes of batch N to a spare pinned pair before passing batch N−1 to the CPU writer. It waits for the transfer before returning. This permits overlap with CPU checking and compression while keeping immediate device reuse safe. The last batch drains at flush or scope exit. There is one extra pinned pair and no extra writer thread. The measurements capture the whole change, including buffer reuse. They do not isolate DMA time.

The [same harness](bam_rewrite.mojo) and [workloads](rewrite.md) apply to both modes. The GC path includes device field access, stable selection and gathering. A warmup precedes timed pairs in alternating order. GPU context creation, indexing, explicit fsync and verification are outside the timer. Files are read with warm cache. Every pair had identical compressed output, including 108,901,884 bytes for the HG rewrite and 32,966,205 for the filtered BAM. An independent [record check](verify_rewrite.py) verified the final artifacts against both original inputs. See [raw trials](results/staging/).

## Run the current comparison

The current harness compares per-batch drains with automatic event-based staging. Run from the root in the project environment. DATA points to the directory containing synthetic.bam. The optional argument supplies the HG input. The repeat reuses the built binary.

```bash
MODE=staging bash benchmark/alignments/gpu/run_rewrite.sh path/to/hg.bam
out=.pixi/alignment-gpu/staging
mkdir -p "$out/repeat"
"$out/run" path/to/hg.bam "$out/repeat/hg" 20 16 staging > "$out/repeat/hg.csv"
python benchmark/alignments/gpu/verify_rewrite.py path/to/hg.bam "$out/repeat/hg"
python benchmark/alignments/gpu/report_rewrite.py "$out/repeat"
python benchmark/alignments/gpu/report_rewrite.py benchmark/alignments/gpu/results/staging
```
