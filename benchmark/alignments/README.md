# SAM and BAM writer benchmark

See [BAM GPU benchmarks](gpu/README.md) for framing, field access, gathering, aggregation and rewrite measurements.

The [raw results](results.csv) contain 198 measurements. Each dataset has 100,000 records. The synthetic set uses 150-base reads, seed 67 and the alignment suite's rich scalar and array tags. The real set is the first 100,000 records of a local chromosome 11 BAM sample, exported through samtools 1.25 to SAM and re-encoded to BAM. The real input is not distributed. Its benchmark BAM SHA-256 is `e9b2255c24ac966ea758e8bc4a9623ffacc69936e362780446636828004c2ce9`.

## End-to-end results

Median milliseconds from opening the input through finishing the output, including header handling, reading, serialization and compression. Lower is faster. Inputs were local and repeatedly accessed. Three trials per case ran in shuffled order on Linux x86-64, Intel Core i7-13700K, Mojo 1.3.0, libdeflate 1.27, HTSlib 1.25, noodles-sam 0.96.0, noodles-bam 0.101.0 and noodles-bgzf 0.55.0.

| Input | Rewrite | Workers | BlazeSeq checked | HTSlib | noodles |
|---|---|---:|---:|---:|---:|
| Synthetic | SAM → SAM | 1 | 107.0 | 131.0 | 145.0 |
| Synthetic | SAM → BAM | 1 | 305.3 | 188.8 | 213.6 |
| Synthetic | BAM → SAM | 1 | 151.3 | 99.4 | 78.7 |
| Synthetic | BAM → BAM | 1 | 184.7 | 159.7 | 150.1 |
| Synthetic | BAM → BAM | 4 | 76.0 | 74.6 | 33.8 |
| Real | SAM → SAM | 1 | 66.4 | 100.9 | 100.1 |
| Real | SAM → BAM | 1 | 304.9 | 287.8 | 278.5 |
| Real | BAM → SAM | 1 | 140.3 | 106.0 | 70.5 |
| Real | BAM → BAM | 1 | 276.2 | 298.2 | 249.3 |
| Real | BAM → BAM | 4 | 83.9 | 104.3 | 62.1 |

BlazeSeq was fastest on checked SAM copies. Both peers were faster on format conversions. With four workers, the real BAM copy took 82.3–85.2 ms in BlazeSeq, 103.0–111.6 ms in HTSlib and 61.4–67.0 ms in noodles. Maximum process RSS was 16,868, 7,616 and 6,076 KiB respectively. Output sizes were 11,172,000, 11,106,831 and 11,168,649 bytes.

The readers use their single-threaded paths. BAM output requests level 6 in each API. Codecs can map the same level to different settings. The parallel rows compare API settings, not identical thread budgets. BlazeSeq counts the caller in four workers. HTSlib and noodles receive four compression workers and can use additional threads. Each library uses its native record path and performs different validation work. These are elapsed times on these files, not general speedup guarantees.

## Writer cost and indexing

Preload runs retain encoded owners before starting the timer and include output open, header and close. RSS covers the entire process including preload. In BlazeSeq, raw copies still validate each record. Raw copies and indexing are separate workloads without matched peer timings.

| BlazeSeq operation | Workers | Synthetic ms | Real ms |
|---|---:|---:|---:|
| SAM → SAM preloaded, checked | 1 | 56.2 | 41.5 |
| SAM → SAM preloaded, raw | 1 | 52.9 | 24.0 |
| SAM → SAM end-to-end, raw | 1 | 88.0 | 49.0 |
| BAM → BAM preloaded, checked | 1 | 163.6 | 245.0 |
| BAM → BAM preloaded, raw | 1 | 128.5 | 207.3 |
| BAM → BAM end-to-end, raw | 1 | 143.0 | 243.1 |
| BAM → BAM with integrated index | 4 | 78.8 | 94.1 |
| BAM → BAM with second-pass index | 4 | 86.4 | 120.8 |

The preloaded checked and raw paths exposed repeated field formatting as a cost. Reusing validated auxiliary bytes on same-format writes brought the synthetic checked SAM median from 218.2 to 107.0 ms. Real BAM copies with four workers fell from 149.6 to 83.9 ms after replacing synchronized groups of blocks with a bounded ring that overlaps compression and serialization. These comparisons use successive builds on the same machine. The CSV captures the optimized run before a cleanup fix for abandoning outstanding jobs on sink failure. Cross-format tag conversion and memory usage remain areas for improvement.

## Reproduce

From the repository root on Linux with GNU time, Rust, C++17 and the alignment suite prerequisites installed, run the following. The data generator replaces the suite's generated synthetic files.

```sh
pixi run alignment-setup
pixi run alignment-build
pixi run alignment-data --records 100000 --rich
pixi run bash benchmark/alignments/build.sh
pixi run python tests/alignments/writer_interop.py
pixi run python benchmark/alignments/bench.py .pixi/alignment-suite/data/synthetic --results /tmp/writers.csv
```

Add an optional second path stem such as `/data/real` for coordinate-sorted, indexed-compatible `real.sam` and `real.bam` with matching rows. Use a unique stem for each dataset. The benchmark checks the first output of each case outside timing by hashing samtools-rendered rows, fully decoding BlazeSeq outputs with noodles and checking index statistics. The interop test compares exact uncompressed BAM bodies, checks headers, compressed SAM, incompressible blocks, EOF and samtools region queries using both index formats.
