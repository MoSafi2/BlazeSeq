# Selective BAM workflows

[Window recycling measurements](scaling/recycling/README.md) compare batch storage and retention against the previous reader. [Grouped reader measurements](scaling/grouped/README.md) cover the integrated reader on four and eight cores. The [scaling and placement experiments](scaling/README.md) cover the earlier rolling reader on 4–28 cores. Historical probes that import private per-member scheduler types require the library sources at `6fb850b3`. The public workflow drivers below use the same API on both revisions.

Each example reads one complete compressed BAM and produces a usable count or table. Compare [Mojo](blaze.mojo), [C++](hts.cpp) and [Rust](noodles.rs) side by side. Both Mojo loops pass a borrowed alignment into the same `Summary.add`. No driver requests a fully decoded record.

## Four physical cores · rolling BGZF

The previous reader joined a group of 16 members before delivery. The rolling reader admits up to eight, waits for the head and lets workers inflate later members while the application consumes data. Both versions use the default runtime wait policy. The [postmortem](postmortem.md) and [profiling results](profiling/README.md) describe the previous reader.

**Median elapsed seconds, lower is better.** The same six implementations ran in shuffled order for each workload. All 108 timed passes and 36 warm-ups matched the independent references. In the [paired trials](paired.csv), `scalar` means `next_view()` and `batch` means `reader^.batches()`. The prefix `old-` marks binaries built before the scheduler change.

| BAM | Workflow | Cores | Previous views | Previous batches | BlazeSeq views | BlazeSeq batches | HTSlib | noodles |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| atac | flags | 4 | 2.877 | 1.009 | 1.008 | 1.004 | 1.248 | 1.055 |
| atac | fragments | 4 | 2.734 | 1.008 | 1.011 | 1.013 | 1.300 | 1.064 |
| rna | mapq | 4 | 6.169 | 1.981 | 1.984 | 1.985 | 2.663 | 2.151 |
| rna | junctions | 4 | 6.965 | 2.269 | 2.139 | 2.282 | 2.715 | 2.150 |
| ont | hp1 | 4 | 3.126 | 1.808 | 1.797 | 1.805 | 1.985 | 1.792 |
| ont | yield | 4 | 3.383 | 1.804 | 1.804 | 1.794 | 1.971 | 1.819 |

Views took 8–26% less elapsed time than stock HTSlib on these inputs. Against noodles the view advantage was 4–8% on ATAC and RNA MAPQ. The other three medians differed by less than 1%, within run variation. Noodles used 0.8–6.3% fewer CPU-seconds relative to the rolling views (depending on workload). Batches remained within 1% of their previous medians.

**View speedup and process CPU time.** Speedup divides previous median elapsed time by rolling median elapsed time. CPU seconds sum all threads, including helpers.

| Workflow | View speedup | Previous view CPU s | Rolling view CPU s | Previous batch CPU s | Rolling batch CPU s |
|---|---:|---:|---:|---:|---:|
| flags | 2.85× | 7.806 | 3.752 | 3.840 | 3.835 |
| fragments | 2.70× | 7.571 | 3.688 | 3.757 | 3.754 |
| mapq | 3.11× | 17.423 | 7.225 | 7.437 | 7.447 |
| junctions | 3.26× | 18.679 | 7.762 | 8.060 | 8.061 |
| hp1 | 1.74× | 8.623 | 5.856 | 5.906 | 5.886 |
| yield | 1.87× | 8.613 | 5.842 | 5.877 | 5.861 |

**Average busy cores.** Median process CPU seconds divided by elapsed seconds.

| BAM | Workflow | Cores | Previous views | Previous batches | BlazeSeq views | BlazeSeq batches | HTSlib | noodles |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| atac | flags | 4 | 2.718 | 3.807 | 3.723 | 3.820 | 3.310 | 3.397 |
| atac | fragments | 4 | 2.765 | 3.727 | 3.646 | 3.700 | 3.235 | 3.389 |
| rna | mapq | 4 | 2.824 | 3.753 | 3.642 | 3.755 | 3.245 | 3.258 |
| rna | junctions | 4 | 2.682 | 3.553 | 3.629 | 3.533 | 3.223 | 3.383 |
| ont | hp1 | 4 | 2.759 | 3.270 | 3.259 | 3.261 | 3.319 | 3.222 |
| ont | yield | 4 | 2.540 | 3.258 | 3.251 | 3.266 | 3.326 | 3.167 |

Use `--metric speedup` for ratios relative to current four-core views, `spread` for (max − min) / median in percent, or `cpu_seconds` and `peak_mib` for resource use. The [prior four-core measurements](trials.csv) and [earlier one- and eight-core trials](historical.csv) remain available for the postmortem.

## What each pass computes

| Workflow | Definition | Independent check |
|---|---|---|
| ATAC `flags` | All 16 integer categories, split by QC pass/fail. Row IDs follow TSV order after dropping percentages. | [samtools flagstat](https://www.htslib.org/doc/samtools-flagstat.html) `-O tsv` |
| RNA `junctions` | Exclude `0x904`. Count each CIGAR `N` by reference ID and 0-based half-open interval. No strand grouping or read deduplication. | [pysam find_introns](https://pysam.readthedocs.io/en/latest/api.html#pysam.AlignmentFile.find_introns) per reference on sorted input. 184,374 junctions and 5,900,220 observations. |
| ONT `hp1` | Count integer `HP=1` across all records, including non-primary alignments. | [samtools view](https://www.htslib.org/doc/samtools-view.html) `-c -d HP:1`. 88,592 records. |
| ATAC `fragments` | One observation per proper pair via read 1. Require `0x43`, exclude `0xf0c`, MAPQ 30–254, nonzero TLEN. Bin absolute TLEN, with 2001 for overflow. | pysam. 601,741 fragments across 1,247 bins. |
| RNA `mapq` | Primary alignments, exclude `0x900`. Separate mapped unknown (255) and unmapped (256). | pysam. 32,751,023 records including 24,764,482 unknown and 792,305 unmapped. |
| ONT `yield` | Exclude `0xf04`, MAPQ 20–254. Sum records and stored sequence lengths including soft clips by HP (missing/0, 1, 2, other). | pysam. HP1 and HP2 contain 653,876,964 and 638,706,455 bases respectively. |

The last three are custom QC examples. [Reference generation](reference.py) uses samtools 1.25 and pysam 0.24.1. The timed drivers implement the calculations themselves. The runner compares a SHA-256 digest of every complete output table against the reference after sorting rows, retaining duplicates. The ONT examples assume integer HP tags. Matching outputs on these inputs does not establish identical validation on malformed files.

## Corpus

| Complete BAM | Compressed bytes | Alignments | Characteristics |
|---|---:|---:|---|
| [ENCODE ATAC-seq ENCFF852RRY](https://www.encodeproject.org/files/ENCFF852RRY/) | 1,150,976,174 | 30,130,250 | All primary, mapped and properly paired. Particularly uniform flags. |
| [ENCODE RNA-seq ENCFF461CDH](https://www.encodeproject.org/files/ENCFF461CDH/) | 2,369,004,089 | 64,428,797 | 31,677,774 secondary alignments. |
| [ONT NA07348 haplotagged BAM](https://ont-open-data.s3.amazonaws.com/pgx_as_2025.07/analysis/cohort_2/output/NA07348/NA07348.haplotagged.bam) | 2,172,649,724 | 678,277 | Adaptive sampling, long reads, 58,578 secondary and 18,946 supplementary. |

## Measurement

- Intel Core i7-13700K, Linux. Pin each process to four physical P-cores (8,6,10,12). One process at a time. The requested reader worker count and `MODULAR_NUM_THREADS` equal the CPU budget. Helper threads share that budget.
- BlazeSeq `9632a9ce` and the rolling BGZF change with Mojo 1.3.0, `-O3 -g2`, `next_view()` or `reader^.batches()`. C++ with GCC 15.2 and stock Bioconda HTSlib 1.25 `ha79157c_0` using `sam_read1`. Rust 1.95 and noodles-bam 0.101.0, noodles-bgzf 0.55.0 with libdeflate and reusable `bam::Record`. All aggregate on one caller thread. Libraries can parallelize input processing.
- [Runner](run.py) shuffles cases and readers with seed 67. One warm-up round followed by three measured rounds with warm file cache. [Parent timer](../suite/measure.c) includes process startup, open, header, inflation, record access, aggregation and table output to a pipe. Python sorting and verification are outside the timer. The [raw trials](paired.csv) include CPU time and peak RSS in KiB.
- These are application timings. Hash tables, tag lookup, validation, formatting and buffering differ across implementations. A workload paired with a different file changes both the consumer and the input. Avoid attributing the difference to one parser function.

## Reproduce from the project root

Use a stock HTSlib prefix, samtools 1.25 on PATH, Pixi, GCC, Rust, uv and Linux. The BAMs stay under the ignored `.pixi` directory. Select four physical cores with `--cpus` for your topology.

```bash
w=benchmark/alignments/workflows
x=.pixi/workflows
bash "$w/fetch.sh" "$x"
samtools quickcheck "$x"/{atac,rna,ont}.bam
HTSLIB_PREFIX=/path/to/stock/prefix bash "$w/build.sh" "$x"
uv venv "$x/venv"
uv pip install --python "$x/venv/bin/python" pysam==0.24.1
for file in atac rna ont; do
    "$x/venv/bin/python" "$w/reference.py" "$x" samtools "$file"
done
python3 "$w/run.py" "$x" "$x/trials.csv" --cpus 8,6,10,12
python3 "$w/summarize.py" "$x/trials.csv"
```

For a paired run, build the same `blaze.mojo` against `9632a9ce` in a separate checkout with `pixi run mojo build --Werror -O3 -g2 -I .` and pass that binary to `run.py --baseline /path/to/previous/blaze` along with the usual arguments. Unset `MODULAR_THREAD_BUSY_WAIT_US` for both builds.

Run one example directly after building with `MODULAR_NUM_THREADS=4 taskset -c 8,6,10,12 "$x/blaze" "$x/rna.bam" junctions 4 batch`. Substitute `scalar` for single-view traversal. The `hts` and `noodles` binaries take the same first three arguments.
