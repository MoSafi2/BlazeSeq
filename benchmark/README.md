# BlazeSeq Benchmarks

Parser and throughput tasks save generated files under `benchmark/results/`, including plots in `benchmark/results/assets/`. Git ignores this directory. Keep run-specific reports and traces there or outside the checkout.

## Quick reference

| Benchmark | Command | Description |
|-----------|---------|-------------|
| **BlazeSeq throughput** (file) | `pixi run -e benchmark benchmark-throughput` | ~3 GB on tmpfs/ramfs, batches/records/views with hyperfine |
| **BlazeSeq throughput** (validation regimes) | `pixi run -e benchmark benchmark-throughput-validation` | 3x3 comparison: mode (`batches`/`records`/`views`) vs validation (`none`/`ascii`/`ascii_quality`) |
| **BlazeSeq throughput** (memory) | `pixi run -e benchmark benchmark-throughput-memory` | In-process FASTQ, parse-only timing, JSON + plots |
| **Parser comparison** (plain) | `pixi run -e benchmark benchmark-plain` | BlazeSeq vs needletail, seq_io, kseq on 3 GB plain FASTQ |
| **FASTQ batch vs record-set** | `pixi run -e benchmark benchmark-fastq-batch-vs-paraseq` | BlazeSeq batches vs paraseq RecordSets vs seq_io RecordSets on 3 GB FASTQ |
| **Parser comparison** (gzip) | `pixi run -e benchmark benchmark-gzip` | Decompress + parse; BlazeSeq multi-threaded (default 4 threads) |
| **Parser comparison** (gzip, 1 thread) | `pixi run -e benchmark benchmark-gzip-single` | Fair single-threaded comparison |
| **Plot results** | `pixi run -e benchmark benchmark-plot` | Generate PNGs from JSON in `benchmark/results/assets/` |

## BAM on the GPU

The [BAM benchmarks](alignments/gpu/README.md) cover record framing, field
access, gathering, rewriting, coverage and pileup.

## FASTQ alignment scoring

The [Needleman–Wunsch benchmark](nw_gpu/README.md) compares a multicore
CPU and GPU on a 40-base reference. It reports overall and alignment-only
speedups using the same two workloads as the minimizer benchmark.

## FASTQ minimizer extraction

The [minimizer benchmark](minimizers/README.md) measures file-to-sketch and
compute-only performance for two CPU and two GPU implementations. It includes
synthetic 150 bp and variable-length 5–40 kb workloads.

## FASTQ device ingestion

Run the standalone benchmark from the repository root with a supported GPU.
All modes create a device context before timing.

```bash
pixi run -e dev mojo build -O3 -I . benchmark/fastq-parser/run_blazeseq_device.mojo -o /tmp/fastq-device
for mode in views host raw packed full; do
    /tmp/fastq-device reads.fastq "$mode" 6 4096 33554432
done
```

The optional arguments are repetitions, maximum rows per batch and total
pinned bytes. Use `views` for borrowed records and `host` for a reusable CPU
batch. The GPU modes reuse the destination and synchronize before stopping
the clock. `raw` and `packed` transfer sequences and endpoints, with
`packed` requiring uppercase ACGTN. `full` also transfers identifiers,
identifier endpoints and qualities. Timings include opening and reading
the file and exclude downstream kernels and downloads.

Discard the first timing in each process for a warm comparison. Compare
median `elapsed_ns` for the same mode, input and limits. Verify the record
and base totals match. Batch counts can vary with memory pressure and
are zero in view mode.

## Full native library comparison

```bash
pixi run -e benchmark benchmark-libraries
```

This runs the existing C, Rust, and Mojo runners on the same generated inputs: a 3 GiB FASTQ target (plain, gzip, and 4096-record batches) and a 1 GiB multiline FASTA target. Each command gets three warmups and fifteen measured runs, pinned to CPU 2. Input sizes and SHA-256 hashes, matching record/base counts, toolchain/library versions, native compiler flags, raw timing samples, and a plot are saved under `benchmark/results/mojo_1_2_comparison/`. CPU governor, turbo, and SMT settings are left unchanged. This entry point currently targets Linux and requires host GCC.

Gzip is single-threaded; BlazeSeq currently delegates to GZFile. BlazeSeq batches copy records into structure-of-arrays buffers, while Rust RecordSets retain views; this measures the existing APIs rather than identical allocation work. Generated inputs live in a fresh `/tmp/blazeseq-libraries-*` directory. Reuse or customize the scratch location and sizes through `benchmark/scripts/compare_libraries.py --help` inside the benchmark environment.

## Prerequisites

| Tool | Purpose | Install |
|------|---------|--------|
| pixi | Mojo, hyperfine, Rust | See [Install pixi](#install-pixi) below |
| C compiler | kseq (plain C) | gcc or clang (system; not in pixi) |

The pixi **benchmark** environment supplies Mojo, hyperfine, and Rust. Install a C compiler yourself for the kseq benchmark.

On Linux, **sudo** is needed for ramfs/tmpfs mount/umount (or the script uses `/dev/shm`). For strict CPU timing (performance governor, disable turbo), **sudo** may be required for `cpupower` and `/sys/.../intel_pstate/no_turbo`.

### Mount type: `--ramfs` or `--tmpfs`

File-based benchmark scripts (plain comparison, gzip comparison, throughput) accept an optional mount type so the synthetic FASTQ lives in RAM:

- **`--ramfs`** — Use a ramfs mount (no size limit, no swap). This is the **default** and what the pixi benchmark tasks use.
- **`--tmpfs`** — Use a tmpfs mount with a 5 GB size limit (`-o size=5G`).

Examples (from repository root):

```bash
python benchmark/fastq-parser/bench.py run --workload parser --format plain --fs ramfs
python benchmark/fastq-parser/bench.py run --workload parser --format plain --fs tmpfs
python benchmark/fastq-parser/bench.py run --workload parser --format gz --fs ramfs --gzip-threads 8
./benchmark/throughput/run_throughput_benchmarks.sh --tmpfs
```

The pixi tasks `benchmark-plain`, `benchmark-gzip`, `benchmark-gzip-single`, and `benchmark-throughput` all pass **`--ramfs`** by default.

### Install pixi

```bash
curl -fsSL https://pixi.sh/install.sh | bash
```

Ensure `~/.local/bin` is on your `PATH`. From the **repository root**:

```bash
pixi install -e benchmark
```

---

## 1. BlazeSeq-only throughput

### File-based (hyperfine)

Generates ~3 GB synthetic FASTQ on tmpfs/ramfs, then runs batches / records / views with hyperfine:

```bash
pixi run -e benchmark benchmark-throughput
```

### In-memory (MemoryReader)

Generates ~3 GB FASTQ in process (no disk I/O), reads via `MemoryReader`. Timing is measured inside Mojo (parse-only); the script runs each mode multiple times, captures `parse_seconds`, and writes JSON + plots (no hyperfine):

```bash
pixi run -e benchmark benchmark-throughput-memory
```

- Override size and runs: `SIZE_GB=1 BENCH_RUNS=3 ./benchmark/throughput/run_throughput_memory_benchmarks.sh`
- Run once (default 3 GB): `pixi run mojo run -I . benchmark/throughput/run_throughput_memory_blazeseq.mojo [size_gb] <mode>` (mode: `batches` | `records` | `views`).

### Validation-regime comparison (file-based, hyperfine)

Runs all 9 combinations of parser mode and validation regime:

- Modes: `batches`, `records`, `views`
- Validation: `none`, `ascii`, `ascii_quality` (quality check with ASCII enabled)

```bash
pixi run -e benchmark benchmark-throughput-validation
```

Outputs:

- `throughput_validation_benchmark_results.md`
- `throughput_validation_benchmark_results.json`
- Plots: `benchmark/results/assets/throughput_validation.png`, `benchmark/results/assets/throughput_validation_gbps.png`

---

## 2. Parser comparison (plain FASTQ)

Compares BlazeSeq to **needletail** (Rust), **seq_io** (Rust), and **kseq** (C).

- **Purpose**: Parsing throughput (time to read and iterate over all records). Each implementation counts records and base pairs.
- **Data**: A single **3 GB** synthetic FASTQ (4-line records, read length 100 bp, generic quality). Generated by `benchmark/fastq-parser/generate_synthetic_fastq.mojo`.
- **Location**: File is written to a **tmpfs** (Linux) or `/dev/shm` so reads come from RAM, not disk.

From the **repository root**:

```bash
pixi run -e benchmark benchmark-plain
```

Or run the script directly:

```bash
pixi run -e benchmark python benchmark/fastq-parser/bench.py run --workload parser --format plain --fs ramfs
```

The parser task writes `benchmark_results.json`. Ensure at least ~5 GB RAM for the 3 GB file and tmpfs.

---

## 3. Parser comparison (gzip FASTQ)

Compares **decompress + parse** across kseq (C + zlib), seq_io (Rust, flate2), needletail (Rust), and BlazeSeq (FastqReader).

- **Data**: Same 3 GB synthetic FASTQ, compressed with `gzip` to a single `.fastq.gz`; only the compressed file is used during hyperfine.
- **Output**: Separate from plain benchmark — `benchmark_results_gzip.json` (multi-threaded) or `benchmark_results_gzip_single.json` (single-threaded).

### Decompression concurrency

| Parser | Backend | Concurrency |
|--------|---------|-------------|
| kseq, needletail, seq_io | zlib / flate2 | **Single-threaded** |
| BlazeSeq | rapidgzip | **Multi-threaded** (default 4 threads; override with `--threads` or `GZIP_BLAZESEQ_THREADS`) |

So the default gzip benchmark is **multi-threaded (BlazeSeq) vs single-threaded (others)**. For a fair single-threaded comparison, use the single-threaded gzip benchmark.

### Run gzip benchmark

**Multi-threaded** (BlazeSeq default 4 threads):

```bash
pixi run -e benchmark benchmark-gzip
pixi run -e benchmark benchmark-gzip 8   # 8 threads
pixi run -e benchmark benchmark-gzip 0   # all available threads
```

**Single-threaded** (BlazeSeq 1 thread; all tools pinned to one core):

```bash
pixi run -e benchmark benchmark-gzip-single
```

Or: `python benchmark/fastq-parser/bench.py run --workload parser --format gz --fs ramfs --gzip-threads 1`

---

## Methodology (tmpfs / ramfs)

To measure **parser CPU throughput** rather than storage speed, the benchmark file lives in RAM.

1. A temporary directory is created (`mktemp -d`).
2. On **Linux**, either **ramfs** or **tmpfs** is mounted on that directory, depending on the script option: `--ramfs` (default; pixi uses this) or `--tmpfs` (tmpfs with `-o size=5G`). The synthetic file is written there.
3. The file is generated by `benchmark/fastq-parser/generate_synthetic_fastq.mojo`.
4. Parsers run against the same file path; after the benchmark, the mount is unmounted.

If sudo is not available on Linux, the script falls back to a directory under `/dev/shm`. On **macOS**, a normal temporary directory is used unless you set up a ramdisk manually.

### Parameters

| Parameter | Value |
|-----------|--------|
| File size | 3 GB |
| Read length | 100 bp |
| Quality schema | generic (Sanger-like) |
| hyperfine warmup | 3 |
| hyperfine runs | 15 |
| hyperfine output | JSON and optional Markdown in `benchmark/results/` |

---

## CPU benchmark environment (Linux)

To reduce timing variation (frequency scaling and turbo can cause ~5–15% variation):

1. **Performance governor**: `cpupower frequency-set -g performance` (requires `cpupower`, e.g. `linux-tools-common`).
2. **Disable turbo** (Intel): `echo 1 | sudo tee /sys/devices/system/cpu/intel_pstate/no_turbo`. Not applied on AMD or if the path is missing.
3. **Disable hyperthreading / SMT** (optional): set `DISABLE_HYPERTHREADING=1` (or `true|yes|on`). Best-effort and only applies if `/sys/devices/system/cpu/smt/control` exists; requires `sudo` to write the setting.
4. **Pin to cores**: Hyperfine runs under `taskset -c "$BENCH_CPUS"` (default core `0`). Override with `BENCH_CPUS=0-3` etc.

Governor, turbo, and SMT state are **restored on exit**. If `cpupower`/`taskset` is missing, the scripts still run but skip the corresponding step.

---

## Plotting results

After any benchmark, generate **column plots with error bars** from the hyperfine JSON:

- **Script**: `benchmark/scripts/plot_benchmark_results.py`
- **Output**: PNGs in `benchmark/results/assets/` (e.g. `parser_plain.png`, `parser_gzip.png`, `throughput.png`, `throughput_gbps.png`, `throughput_validation.png`, `throughput_validation_gbps.png`).

Plotting runs automatically after hyperfine when Python and matplotlib are available. To plot existing results without re-running:

```bash
pixi run -e benchmark benchmark-plot
```

Optional args for the plot script: `--runs`, `--size-gb`, `--reads`, and for gzip `--threads`:

```bash
pixi run -e benchmark python benchmark/scripts/plot_benchmark_results.py --repo-root . --json benchmark/results/benchmark_results.json
```

---

## Interpreting results

- **Time**: hyperfine reports mean/median run time (seconds). Lower is better.
- **Throughput**: For a 3 GB file, GB/s = `3.0 / time_seconds`.
- The script checks that all parsers report the same `records` and `base_pairs`; differences in time are from parsing/iteration, not I/O or correctness.

### Parser versions to report

- **BlazeSeq**: `pixi run mojo --version`
- **needletail**: `benchmark/fastq-parser/needletail_runner/Cargo.toml`
- **seq_io**: `benchmark/fastq-parser/seq_io_runner/Cargo.toml`
- **kseq**: vendored from [lh3/seqtk](https://github.com/lh3/seqtk) (kseq.h)
