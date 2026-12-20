# Mojo 1.3 migration review

## Review order

| Phase | Commits in branch order | Evidence on Linux x86-64 |
|---|---|---|
| 1 Toolchain | d8493b7a through 2d8de79f | 548 CPU tests on the original and syntax port |
| 2 Storage | 9c565192 through 6599c291 | 117 isolated tests and integrated CPU suite |
| 3 FASTQ | 566e5fc5 through 3250b670 | Borrow rejection and quality edge cases |
| 4 Records | d14503f3 through 7901856f, then 072fddd1 | 200 focused checks and inline comparison |
| 5 Compression and pairs | 704d1f6d through f9fcdd9f | zlib, rapidgzip-mojo 0.2.0, shared budget and split-header pipe |
| 6 Consumers | 817101b5 through 367db45e | 563 CPU tests including 62 AGAT fixtures, 102 documentation pages and three reader examples |
| 7 Verification | d99b2a18 and this report | Positive compile control and five intended failures, sm_89 build, six RTX 4070 tests |

The CPython 3.14 Linux wheel passed seven tests in an isolated environment, with three native type deprecation warnings. Conda build 1 ran the installed Mojo smoke test and checked for the shim. Linux ARM64, macOS ARM64 and other Python versions await native CI. The bridge uses the 0.2.0 shim with a duplicated descriptor via /dev/fd. Verify descriptor handling on macOS before release.

## Plain FASTQ before Phase 8

Medians in milliseconds on an i7-13700K, logical CPU 4, warm page cache, -O3, two warm-ups and eleven measured traversals per input. The mixed consumer includes opening the file. Fixed input has 100,000 rows and 15,200,000 bases. Varied input has 250,000 rows and 40,749,936 bases. All timed counts and base totals matched. The behavioral fixture also checked both quality schemas, clean EOF, missing files and malformed input. Truncated qualities now fail checked reads.

| Source | Input | Views | Owned | Batch 4096 | Batch 2 |
|---|---|---:|---:|---:|---:|
| Original 1.2 | fixed | 3.100 | 9.142 | 5.993 | 11.490 |
| Syntax port 1.3 | fixed | 3.012 | 9.101 | 5.905 | 11.529 |
| Integrated path | fixed | 3.352 | 6.642 | 4.750 | 25.911 |
| Direct file | fixed | 3.304 | 6.598 | 4.561 | 25.852 |
| Original 1.2 | varied | 9.208 | 25.562 | 17.388 | 32.172 |
| Syntax port 1.3 | varied | 8.920 | 24.917 | 17.343 | 32.777 |
| Integrated path | varied | 9.530 | 19.175 | 16.971 | 70.268 |
| Direct file | varied | 9.513 | 18.285 | 16.533 | 70.506 |

Run the following on an available core, adjusting affinity as needed. The original and syntax port use their corresponding FastqParser constructor with FileReader. Output shows mode, trial, traversal, rows, bases and nanoseconds.

```sh
python3 benchmark/migration/fixtures.py /tmp/blaze-input
taskset -c 4 pixi run mojo run -O3 -I . benchmark/migration/mixed.mojo /tmp/blaze-input/bulk.fastq /tmp/blaze-input/varied.fastq
```

The individual BlazeSeq runners were exercised directly to avoid mounting RAM filesystems. Five-run process medians including startup on fixed input were 11.26 ms plain, 17.81 ms serial gzip and 22.79 ms with four workers. The gzip file was only 137,075 bytes. This case shows startup cost and gives no basis for a parallel scaling claim. Validation modes took 11.87, 12.67 and 13.30 ms for structural, ASCII and ASCII plus quality respectively. One GiB generated in memory yielded 4,925,421 rows at 7.02 GiB/s. FASTA smoke counted one row and 152 bases. Full multi-library benchmark sweeps remain outstanding.

## Phase 8 performance gate

**Hold for plain FASTQ throughput.** Commit c425a631 splits the initial scan from the resume loop, combines adjacent masks when two vectors fit in a word and limits new batch reservations to the smaller of the requested count and 4096. Reusable batches retain independent allocation hints. Every insertion still validates. A fully unrolled variant took 4.935 ms for fixed mixed views and was discarded.

### Standalone view loop

This consumer compiles only the views loop. It opens a fresh reader for each trial, then counts rows and bases. Three launches per input and revision, two warm-ups and eleven timed samples per launch, reversing run order for the last comparison. Medians across 33 samples follow. Throughput uses decimal GB per second.

| Input | Original ms | Path ms | Original GB/s | Path GB/s | Throughput change |
|---|---:|---:|---:|---:|---:|
| Fixed | 2.409 | 2.568 | 13.03 | 12.23 | −6.2% |
| Varied | 8.773 | 9.034 | 10.25 | 9.95 | −2.9% |

The fixed path medians were 2.552, 2.579 and 2.581 ms. Original medians were 2.469, 2.391 and 2.402 ms. The difference persisted across launch order. The remaining cause is unresolved. A mixed-only benchmark would miss this regression. Hold merge and release.

### Mixed consumer after optimization

Same inputs and timing protocol as Phase 7. Samples checked row and base totals. Values are median milliseconds.

| Source | Input | Views | Owned | Batch 4096 | Batch 2 |
|---|---|---:|---:|---:|---:|
| Original 1.2 | fixed | 3.123 | 9.120 | 5.991 | 11.523 |
| Syntax port 1.3 | fixed | 3.032 | 9.060 | 6.012 | 11.635 |
| Path | fixed | 3.034 | 6.038 | 4.677 | 9.363 |
| Direct | fixed | 3.076 | 6.577 | 4.536 | 9.119 |
| Original 1.2 | varied | 9.237 | 25.450 | 17.306 | 32.112 |
| Syntax port 1.3 | varied | 8.980 | 24.908 | 17.503 | 32.658 |
| Path | varied | 9.229 | 17.374 | 16.990 | 31.742 |
| Direct | varied | 9.238 | 18.343 | 16.626 | 31.200 |

View median absolute deviations were 0.016 and 0.037 ms for the path reader and 0.056 and 0.107 ms for the original. Optimized mixed assembly contained no out-of-line calls matching next_view, _scan_record_masks or _Views.__next__. Executable text grew from 92,370 bytes originally and 93,482 in the syntax port to 97,684. Throughput takes priority over that increase.

A separate compiled Linux probe constructed a reader and one reusable FastqBatch per pass over varied input. RSS started at 11,956 KiB and reached 15,892 KiB by pass three. It remained there after destruction through pass five. This measures process residency including allocator retention. The final three passes took 13.76, 13.69 and 13.65 ms.

Final checks passed 565 CPU tests, six GPU tests on the RTX 4070, the sm_89 build, the compiler controls and seven clean wheel tests. Reconstructed records matched source SHA-256 digests on fixed and varied files and on fixed gzip with one and four workers. Native ARM checks remain pending.
