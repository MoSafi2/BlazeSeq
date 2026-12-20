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

### Follow-up on the standalone hold

The reader now borrows a record span, retains its validated base count and
slices fields on demand. Independent views still accept separate spans.
Records beyond the compact 32-bit offset range use separate slices too.
The oversized fallback was reviewed but not exercised with a >4 GiB record.
Packing an owned record reserves the checked total once.

GDB stepping between successive scanner entries on a fixed record counted
319 instructions at b882fd3a and 281 after this change. Four carriage-return
comparisons became two. This trace measures one path, not cycles. A length-only
consumer can omit ID processing and field construction. A mixed executable
also changes code placement and cache behavior, so its timings alone cannot
establish standalone performance. The original timing gap has no proven
single hardware cause.

Median milliseconds on CPU 4, including opening the file. Each launch had
two warm-ups and eleven timed traversals. The first compiled comparison
used five launches, the isolated repeat used 18 randomized launches, and
the Mojo run check used three launches with rotating order.

| Consumer | Fixed 1.2 | Fixed b882fd3a | Fixed new | Varied 1.2 | Varied b882fd3a | Varied new |
|---|---:|---:|---:|---:|---:|---:|
| Standalone first | 2.686 | 2.579 | 2.687 | 9.014 | 8.897 | 9.134 |
| Standalone repeat | 2.722 | 2.669 | 2.671 | 9.070 | 9.076 | 9.125 |
| Standalone Mojo run | 2.723 | 2.651 | 2.671 | 8.917 | 9.483 | 8.987 |
| Mixed views | — | 3.035 | 3.034 | — | 9.235 | 9.076 |
| Three field lengths | — | 2.727 | 2.629 | — | 9.096 | 8.984 |
| Owned, sampling all fields | — | 6.175 | 5.478 | — | 18.405 | 16.703 |

The first standalone slowdown against Phase 8 shrank to 0.07% fixed and
0.54% varied on repeat. The earlier 6.2% loss against 1.2 did not reproduce.
One Phase 8 varied Mojo run launch had an 18.210 ms median. Use the longer
compiled repeat for comparison. The owned test reads the first byte of
each field because length alone can let the optimizer discard payload work.

Generated public Mojo documentation JSON matched byte for byte. FastqView
retained 64-byte size and alignment. Rebuild consumers after private layout
changes. Checks passed for 567 CPU tests, six GPU tests, five negative
borrow checks and seven installed-wheel tests. Plain and gzip reconstruction
digests matched, including four-thread gzip. Native ARM remains unverified.

### Direct comparison with the pre-migration baseline

The plain FASTQ hold is cleared on this host. Fresh builds compared
af4c4e17 (Mojo 1.2.0) with 0a5c11a1 (Mojo 1.3.0). Both used -O3 on
logical CPU 4 of the same i7-13700K. Each workload had ten launches per
revision with alternating order, two warm-ups and eleven measured file
opens and traversals per launch. Counts and corresponding digests agreed.
Times are medians in milliseconds. Gains compare throughput, computed
as baseline time divided by new time minus one.

| Workload | Fixed 1.2 | Fixed 1.3 | Gain | Varied 1.2 | Varied 1.3 | Gain |
|---|---:|---:|---:|---:|---:|---:|
| Standalone views | 2.803 | 2.724 | 2.9% | 9.338 | 9.318 | 0.2% |
| Mixed views | 3.220 | 3.071 | 4.9% | 9.474 | 9.301 | 1.9% |
| Three field lengths | 2.940 | 2.724 | 7.9% | 9.822 | 9.319 | 5.4% |
| Owned, sampling all fields | 9.587 | 5.733 | 67.2% | 26.512 | 16.908 | 56.8% |
| Batch 4096 | 6.263 | 4.626 | 35.4% | 17.828 | 17.238 | 3.4% |
| Batch 2 | 11.835 | 9.427 | 25.6% | 32.733 | 31.924 | 2.5% |

Standalone views won eight of ten launch pairs on fixed and six of ten
on varied input. Treat the varied result as parity. Owned reads sampled
the first byte of ID, sequence and quality and won all ten pairs on both
inputs. Native ARM verification remains open.

## Phase 9 integration

Linux x86-64 on the same i7-13700K. The package built and 580 CPU tests
in 24 suites passed. The sm_89 build and six device tests passed.
Public API JSON at cab559c9 matched 16962ea1 exactly.

- 16962ea1 (9C) removed five fields from the public paired reader by
  convention. Counting sources observed one read per mate on break,
  return or body failure and two on complete traversal including EOF.
  Resumption still reported the shorter side at the original position.
- 0a6bfe9b (9A) accepted unterminated lines at the exact limit. A hard
  limit probe can consume an excess byte, so a failed probe must never
  let a retry accept a truncated line.
- e7144988 (9B) passed the positive control and all 13 rejection cases.
- cab559c9 (9D) exercised a failing source and concatenated gzip members.
  With three rows per member and a large destination, a corrupt second
  CRC left three committed rows. A truncated second trailer left six.
  The next checked read failed in both cases. Treat output as provisional
  until successful completion when integrity of the whole input matters.

An instrumented copy logged the range offered to each scanner invocation
on one 524,288-base CRLF record. A 16-byte initial capacity and at most
257 bytes per refill produced 4,090 contiguous ranges covering all
1,048,587 bytes exactly once. No instrumentation ships in the library.

With CPU affinity restricted to one through four logical cores, automatic
selection reported the corresponding budget. Two seekable mates used
serial reads at budgets one and two, then 2+1 and 2+2. Splitting a gzip
header across two pipe writes produced serial pipe input and three
requested workers for its seekable mate at budget four. Each run checked
three paired sequences. These are selected routes, not worker occupancy.
Quota-only CPU limits and native Linux ARM64 and macOS ARM64 remain unverified.

### Plain FASTQ after Phase 9

All four optimized consumer executables were byte-identical to their
pre-Phase 9 builds at 0eb69e9b. The direct 1.2 comparison used the same
ten-launch method as above. Throughput changes follow.

| Consumer | Fixed | Varied |
|---|---:|---:|
| Standalone views | +2.97% | −1.81% |
| Mixed views | +2.72% | +1.35% |
| Three field lengths | +7.06% | +3.60% |
| Owned, sampling all fields | +68.86% | +55.82% |
| Batch 4096 | +32.96% | +4.59% |
| Batch 2 | +28.20% | +4.09% |

An isolated repeat with 30 launches and 330 samples per input and revision
measured 2.657 vs 2.614 ms fixed (+1.66%) and 9.077 vs 9.167 ms varied
(−0.99%). The varied standalone path remains slightly slower than 1.2.
The identical binaries rule out a Phase 9 code generation change here.

## Phase 10 writer verification

Tested with Mojo 1.3.0 on Linux x86-64. Performance work remains deferred.

| Check | Result |
|---|---|
| `pixi run test` | 579 tests passed across 24 CPU suites. |
| `pixi run check-borrows` | All 14 negative controls produced the expected diagnostics, including a write attempted on an unopened scope. |
| `pixi run check-writer` | Python gzip and zlib decoded empty output, forced compression and levels 0, 1, 6 and 9. The midstream prefix decoded before completion. Each stream ended once with no trailing bytes. Forced plain output preserved the original bytes. |
| `pixi run build` | Precompiled package built with warnings treated as errors. A standalone consumer imported the isolated package and emitted streams verified by Python. The writer example and both synthetic generator programs compiled. |
| Linux device errors | Early return from both plain and gzip scopes on `/dev/full` propagated the write failure. |

The tests exercise the generic formatting path directly. Mojo selected the
default representation for BED when its `write_to` receiver was `ref self`.
Matching the `Writable` receiver fixed the output. Exact byte checks cover
BED, GTF, GFF3, FASTQ batches and views, FASTA and consecutive five- and
six-column FAI rows. The complete FASTQ string constructor consumes one
header marker so serialization preserves a second literal marker.

A moved handle shares state through `ArcPointer`. Scope exit removes the
backend from that state. Expired handles and repeated entry are rejected
at runtime. Callers must still leave borrowed files and lists alone until
scope exit. No cross-thread sharing guarantee is provided.

## Phase 11 GPU lifecycle verification

Tested with Mojo 1.3.0 on Linux x86-64 and an NVIDIA RTX 4070. No throughput
measurements were taken.

| Check | Result |
|---|---|
| CPU suite and package build | 580 CPU tests passed. The precompiled package built with warnings treated as errors. |
| Compiler rejection checks | 22 passed. New controls cover an invalidated reader borrow, stale packed words, missing fields, wrong element and destination types, encoding on quality and both download methods on partial batches. |
| GPU verification | All 17 tests passed on hardware. Compute Sanitizer memcheck reported zero errors for the 11 streaming tests. Both GPU examples and all hardware tests cross-compiled for SM 89. |
| Documentation | The packed example and both guide snippets ran on the three-record fixture. The site built 164 pages with 1,106 distinct internal links and anchors checked. |

The default adapter creates independently owned `Full[Encoding.raw]`
batches. This keeps the existing synchronous `DeviceFastqBatch` contract
separate. Reuse starts with an owned result of the same layout. The
adapter borrows a source through a pointer narrowed to the reader's owned
storage origin. A plain source pointer allowed an intervening reader
advance in the compiler probe. The negative control now rejects that use.

A 24-byte slot could hold two one-base sequences and endpoints at rest,
but replacing the endpoint array required a peak of 25 bytes. The tests
confirm one row at 24 bytes and two at 25. These limits account for requested
column payloads, excluding allocator overhead and pageable packing scratch.

For raw and packed batches, the retry test limits available device memory
so the first replacement succeeds and the second fails twice. The original
destination and input position remain unchanged. The next successful
delivery consumes the staged prefix once. A separate range fault after
the endpoint submission checks stream cleanup and terminal failure.
These deterministic tests did not exhaust physical memory, provoke a
driver failure or verify other GPU vendors. A destructor cannot report
a delayed failure to its caller. Use explicit context synchronization
when a host-visible completion check is required.
