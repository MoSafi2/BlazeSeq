# Grouped parallel BGZF in BlazeSeq

The baseline is the public reader at 6fb850b3. C is the integrated grouped reader at `33cc5f92`. The same application visits all records through next_view() or encoded batches. Each task reads a whole BAM, computes the summary and emits the result. The driver checks the SHA-256 digest of sorted output against a reference for every run. Fully decoded batches are covered by tests, outside the timing comparison.

The process was restricted to four or eight physical cores on an i7-13700K, using the first four or all eight CPUs in `8,6,10,12,2,4,14,0`. The feeder runs inside that mask. One process ran at a time with warm input files. Each cell is the median of three randomized timed passes in seconds. Trial zero warmed the inputs and is excluded. Percentage changes use the geometric mean of paired median ratios across six workflows. Negative values mean lower cost.

- Mojo 1.3.0 with -O3 -g2. C uses P−1 compute workers, one feeder and the caller with up to 2(P−1) groups of 128 KiB compressed or 64 members.
- Stock HTSlib 1.25, noodles-bam 0.101.0 and noodles-bgzf 0.55.0. Each comparator requested P decompression workers within the same affinity mask. See the [drivers and data sources](../../README.md).
- ATAC has 30,130,250 records, RNA has 64,428,797 and ONT has 678,277.
- [Trial results](runs.csv) · [Medians and ranges](medians.csv) · [Time to first view](latency.csv)


## 4 cores

| Workflow | Old views | C views | Old batches | C batches | HTSlib | noodles |
|---|---:|---:|---:|---:|---:|---:|
| flags | 1.010 | 1.007 | 1.013 | 1.052 | 1.239 | 1.069 |
| fragments | 1.018 | 1.028 | 1.033 | 1.045 | 1.264 | 1.066 |
| mapq | 1.973 | 1.957 | 1.983 | 2.062 | 2.682 | 2.098 |
| junctions | 2.078 | 2.041 | 2.098 | 2.164 | 2.797 | 2.160 |
| hp1 | 1.806 | 1.800 | 1.801 | 1.840 | 1.995 | 1.808 |
| yield | 1.802 | 1.798 | 1.811 | 1.835 | 1.976 | 1.786 |

| Change | Elapsed | CPU | Peak RSS | Voluntary switches |
|---|---:|---:|---:|---:|
| C vs old | -0.4% | -0.9% | +50.9% | -40.8% |
| C_batch vs old_batch | +2.6% | +0.1% | +23.9% | -31.1% |
| C vs hts | -18.7% | -14.4% | +191.7% | -71.8% |
| C vs noodles | -3.6% | +0.1% | +75.3% | +241.1% |
| C_batch vs hts | -15.8% | -11.3% | +156.5% | -71.4% |
| C_batch vs noodles | -0.1% | +3.8% | +54.2% | +246.6% |

First view in ms from open, median of five additional warm runs. RSS in MiB is the larger of the two workflow medians per input.

| File | Old first | C first | Old RSS | C RSS |
|---|---:|---:|---:|---:|
| atac | 1.30 | 2.40 | 12.54 | 22.88 |
| rna | 1.22 | 2.38 | 34.50 | 42.48 |
| ont | 1.16 | 1.53 | 13.15 | 16.50 |

## 8 cores

| Workflow | Old views | C views | Old batches | C batches | HTSlib | noodles |
|---|---:|---:|---:|---:|---:|---:|
| flags | 0.643 | 0.525 | 0.778 | 0.552 | 0.649 | 0.493 |
| fragments | 0.559 | 0.522 | 0.692 | 0.539 | 0.663 | 0.531 |
| mapq | 1.140 | 1.003 | 1.458 | 1.064 | 1.381 | 1.050 |
| junctions | 1.553 | 1.281 | 1.903 | 1.315 | 1.438 | 1.256 |
| hp1 | 0.784 | 0.796 | 0.788 | 0.804 | 1.004 | 0.877 |
| yield | 0.782 | 0.789 | 0.783 | 0.805 | 0.996 | 0.874 |

| Change | Elapsed | CPU | Peak RSS | Voluntary switches |
|---|---:|---:|---:|---:|
| C vs old | -9.0% | -2.6% | +98.3% | -78.2% |
| C_batch vs old_batch | -18.5% | -1.8% | +46.7% | -80.5% |
| C vs hts | -20.1% | -15.3% | +267.1% | -89.1% |
| C vs noodles | -2.9% | +0.3% | +63.0% | +39.1% |
| C_batch vs hts | -17.5% | -11.8% | +203.1% | -89.6% |
| C_batch vs noodles | +0.3% | +4.4% | +34.6% | +33.6% |

First view in ms from open, median of five additional warm runs. RSS in MiB is the larger of the two workflow medians per input.

| File | Old first | C first | Old RSS | C RSS |
|---|---:|---:|---:|---:|
| atac | 2.52 | 2.82 | 14.00 | 36.20 |
| rna | 1.70 | 2.61 | 35.70 | 55.70 |
| ont | 3.31 | 3.46 | 14.50 | 21.43 |
