# SAM and BAM reader suite

See [consuming BAM batch benchmarks](batches.md) for the shared worker pool, raw BAM controls and reproduction commands.

Run from the BlazeSeq repository root on Linux. Use Python 3.11+, Pixi,
a C/C++17 toolchain, Rust with Cargo (tested with 1.95), make, curl,
tar, bzip2 and development libraries for zlib, bzip2, xz and libdeflate.
The first setup downloads a checksum-pinned samtools 1.25 release. Cargo
uses the existing [lockfile](../readers/Cargo.lock).

```bash
pixi run alignment-setup
pixi run alignment-build
pixi run alignment-test
pixi run alignment-diff
pixi run alignment-data --records 100000 --length 150 --rich
pixi run alignment-diff --suite records .pixi/alignment-suite/data/synthetic.{sam,sam.bgz,bam}
pixi run alignment-bench --out .pixi/alignment-suite/baseline.json
```

All generated data, programs and default JSON reports live in
`.pixi/alignment-suite/`. Rebuild after changing reader sources. The
runner checks source and executable hashes before starting. To reuse an
existing installation, skip setup and supply `HTSLIB_DIR` pointing to an
HTSlib source build with `libhts.a` and the same link dependencies, or use
pkg-config. Dataset generation uses the local pinned samtools if available,
otherwise the one on PATH. It replaces the synthetic files on each run.

## Correctness

`alignment-test` tests the Python comparator and reporting code without native
dependencies. `alignment-diff` runs the following checks and writes
`correctness.json`. Use `--out` to preserve separate reports.

| Suite | Comparison |
|---|---|
| `--suite records` | Read each file independently with HTSlib, noodles RecordBuf, BlazeSeq next_view, next_record, next_decoded and both read_into overloads. Compare ordered reference names and lengths, all 11 fields and typed tags in lockstep through EOF. |
| `--suite malformed` | Exercise invalid flags, CIGAR, numeric tags, quality length, CRC and truncated BAM. Require rejection on every BlazeSeq path. Record reference acceptance separately. Fail on signals, Rust panics and timeouts. |
| `--suite queries` | Compare complete ordered hits against a sequential HTSlib scan with an independent CIGAR overlap predicate. Test BAI, CSI, noodles CSI and in-memory builds, including unions, empty hits and the unplaced tail. |
| `--suite pileup` | Compare ordered entries against HTSlib `bam_plp64_auto` with its depth limit raised to `INT_MAX`. Check reference ID, position, name, query offset, base, quality, skip flag, following indel, head and tail. |

The default runs all four suites. With `--suite pileup`, positional paths
select coordinate-sorted files for pileup comparison. With `--suite all`,
paths replace only the record fixtures. Queries and mutations use the
repository fixtures. The generated
rich SAM case includes all seven array types and integer limits. Adjust
`--seed`, `--length`, `--records` and `--rich` in `alignment-data` to
vary the input. SHA-256 values and generation parameters are saved in
`data/manifest.json`.

Each record stream is rendered outside timing. Compare logical integer
values, resolve RNEXT aliases, retain duplicate tags, ignore tag order and
compare float32 values at six significant digits to accommodate HTSlib SAM
formatting. The noodles adapter carries TLEN separately because its SAM
writer rejects the minimum signed 32-bit value. Native CG is ignored only
when it re-encodes the same long CIGAR. This comparison does not establish
bitwise float equality, raw header preservation, MM interpretation or
physical encoding identity. Keep the existing Mojo unit tests for those
contracts. A reference formatter failure fails the comparison.

## Validation timing

Run `pixi run alignment-validation` after building the drivers. The
[validation contract and results](deferred-validation.md) cover encoded
views, encoded owners, field access, explicit validation and full
decoding. The runner pins the expected rejection stage for each input.
BAM scans must reject every noodles native read failure. HTSlib also
checks some fields on read that BlazeSeq checks on access. Full decoding
must reject every malformed input rejected by either peer. It writes
`.pixi/alignment-suite/validation-matrix.csv`.

## Performance

The [Phase 2 report](../../../docs/alignment-phase2.md) compares the
sequential readers before and after the layout and decoding changes.
It includes [paired trials](phase2.csv) and [time to first view](phase2-open.csv).

```bash
# Pin to available logical CPUs on the host. Pass paths before list options.
pixi run alignment-bench /path/to/chr11.bam --cpus 8 --workers 1 --out /tmp/base.json
pixi run alignment-bench /path/to/chr11.bam --cpus 2,4,6,8 --workers 1 2 4 --workload filter full
# After rebuilding the candidate, repeat the first run with --out /tmp/new.json
pixi run alignment-report /tmp/base.json /tmp/new.json
```

Use the [public inputs and reference counts](../README.md#inputs-and-checks)
for longer runs. By default all three synthetic formats run twice for
warm-up and seven times for measurement. The driver shuffles cases per
round using a fixed seed. Files are hashed before timing. Each child
opens its own input, parses the header and reads to EOF. Whole-process
wall time includes startup and teardown. No SAM formatting is timed.

| Mode | BlazeSeq | HTSlib | noodles |
|---|---|---|---|
| scan | Borrowed next_view with deferred BAM contents or SAM tags | Reused bam1_t via sam_read1 | Reused SAM or BAM Record via read_record |
| filter | Same plus FLAG and MAPQ | Same plus core access | Same plus field access |
| full | Reused DecodedAlignment | Reused C++ decoded buffers | Reused RecordBuf |

The filter requires `(FLAG & 2308) == 0` and MAPQ ≥ 30, including 255.
Every trial must match record counts and the workload aggregate across
readers and worker counts. Full decode sums base, quality, CIGAR operation
and tag counts. Use the differential suite separately to check values.
Validation eagerness, packed storage and allocation strategies differ.
Worker counts configure each backend's own threading model. Only worker
count 1 applies to plain SAM. CPU affinity limits the whole process.

`benchmark.json` includes raw trials, medians, median absolute deviation
of elapsed time, CPU seconds, peak RSS in MiB, on-disk MiB/s, records/s,
input hashes, toolchain versions and build metadata. The comparison command
requires matching input hashes, workload matrix, CPU model, affinity and
platform. Positive deltas mean longer elapsed time. Treat small differences
relative to trial dispersion as inconclusive. CI checks totals only.

## Compressed BAM scan profiling

```bash
LD_LIBRARY_PATH="$PWD/.pixi/envs/default/lib" pixi run alignment-scan-profile /path/to/chr11.bam --cpu 8 --trials 5
```

[Measured stage costs and allocations](phase2-scan/README.md) cover
startup, header, BGZF delivery, BAM framing and eager validation in the
original study. The current `scan` counts encoded views. The
[driver](profile_scan.py) uses the same one-worker inputs on every path.
It checks reference counts, inflated byte counts, record counts and
decoded totals. The idle probe never opens the file and runs once per
reader per round. It is listed under the first path in the JSON file.
The output defaults to `.pixi/alignment-suite/scan-profile.json`.

## BAM stage profiling

```bash
pixi run alignment-profile /path/to/chr11.bam --cpu 8 --trials 5
```

Choose an available CPU and allow space under `.pixi/alignment-suite/` for
a temporary uncompressed copy (2.33 GB for chr11). The profiler runs a
compressed HTSlib decode for expected totals and verifies gzip checksums
while inflating once. It then runs the [Mojo stage driver](../stages.mojo)
on the same bytes via `BamReader[FileReader](decoded=...)`. The first
pass checks the records before the internal framing benchmark. One warm-up
round precedes shuffled timed rounds. Output defaults to
`.pixi/alignment-suite/profile.json`.

The `scan` workload counts encoded views. The `checked` workload calls
`validate()` on every view. See the [BAM layout comparison](compact-layout.md) for whole-file and
post-inflation measurements, and the [earlier field tests](field-access.md)
for incremental cursor costs. The separate
`frame` pass reads only record boundaries. Field workloads use the
ordinary encoded view. `walk` checks and visits tags, while `tags` also
stores their typed values in the reusable tag store. The runner checks body
bytes, counts and decoded field totals across workloads. Keep the
field-by-field differential check separate. Differences include compiler
and cache effects and should not be summed.

See the [full chr11 parity and CPU profile](chr11.md) and
[trial measurements](chr11.csv).
