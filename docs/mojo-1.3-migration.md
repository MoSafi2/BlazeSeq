# BlazeSeq migration to Mojo 1.3

**Status** · Implementation in progress. Review each phase on the migration branch.
**Branch** · `codex/mojo-1.3-modernization` from `main` at `7cb7148b0a2fe5940cb8e611dda1077b4c003f32`.
**Design record** · [BlazeSeq modernization for Mojo 1.3](https://chatgpt.com/space/page_cdfc4f5bc74081918a807be44216200f)

## Review and integration rules

Keep the migration on this branch. Review each numbered change as a separate commit. Include its focused tests and update affected examples with the change. The planning commit precedes this sequence. Do not merge intermediate phases into `main`.

A commit can leave the package or downstream consumers broken. Record the command, first relevant diagnostic, affected consumers and repair commit in its message. If a broken root import blocks a focused test, mark it blocked and rerun it at the repair commit. Never count that failure as a passing negative test. Keep the tests active. Avoid compatibility shims whose only purpose is to keep intermediate commits green.

| Phase | Review range | Depends on | Expected recovery |
|---|---|---|---|
| 1. Baseline and toolchain | 1A–1C | Original checkout | 1C restores the package build under 1.3 before changing reader semantics. |
| 2. Storage and input | 2A–2C | 1C | 2C restores byte and line reader tests. Format callers migrate in 3A–4D and 6A–6B. |
| 3. Borrowed FASTQ | 3A–3D | 2C | 3D restores borrowed FASTQ. Owned and batch callers may remain broken until 4D. |
| 4. Owned records and batches | 4A–4D | 3D | 4D restores FASTQ ownership, reuse and staging tests. |
| 5. Compression and pairs | 5A–5D | 2C for decoding, 3D for pairing | 5D joins both paths. 5B requires the separate rapidgzip-mojo release. |
| 6. Consumers and distribution | 6A–6D | 2C for other formats, 4D and 5D for bindings | 6D restores public imports, CPU suite, docs and packages. |
| 7. Release verification | 7A–7B | 6D | No unexplained build or test failures at the proposed merge tip. |
| 8. Performance optimization | 8A–8B | 7B | Repeat plain FASTQ comparisons and resolve regressions before release. |

The ranges are review units. If rapidgzip-mojo is pending, continue with 5C and 6A–6B. Keep 5B, 5D and downstream packaging checks explicitly pending. Do not substitute the existing serial compatibility reader for a passing parallel test.

Run individual Mojo test programs from the repository root through Pixi. For example, use `pixi run mojo run --Werror -I . -D ASSERT=all tests/io/test_readers.mojo`. Run build-only controls with `pixi run mojo build`. Paths under `io/` and format directories below are relative to `blazeseq/` unless stated otherwise.

## Phase 1 — Baseline and toolchain

**Outcome** · A reproducible Mojo 1.2 comparison and a compiling 1.3 starting point. Keep semantic changes out of this phase.

### 1A — Capture compatibility and performance baselines

- Record the original commit, lockfile, compiler and MAX versions, machine, CPU affinity, thread settings, fixture hashes and sizes. Run the existing build and CPU tests before changing dependencies. Capture existing failures separately.
- Exercise empty, valid, malformed-middle, truncated and unreadable inputs through direct calls, ordinary loops, batches and Python. Record delivered counts, diagnostics and the state at failure. Include both quality offsets and a short last batch.
- Run the benchmark subset in phase 7 on the original code. Keep raw machine-specific outputs as review artifacts. Commit reusable fixture definitions and the comparison procedure.
- **Accept when** a reviewer can reproduce the baseline, distinguish existing failures from new failures and compare identical data on the same host. Record if the old parallelism setting actually used serial gzip.

### 1B — Align the compiler, MAX and packaging inputs

- Resolve stable Mojo 1.3 and a compatible MAX release across workspace, build, host and run requirements in `pixi.toml` and `recipe.yaml`. Regenerate `pixi.lock` with Pixi. Keep Linux x86-64, Linux ARM64 and macOS ARM64 targets.
- Check every declared environment for conflicting pins. Save initial compiler errors against the unchanged source for 1C.
- **Accept when** the three platform solves agree on the intended toolchain and `pixi run mojo --version` reports 1.3 on the test host. Distinguish a successful solve from a native build.

### 1C — Restore source compatibility

- Migrate removed syntax, imports, constructors, origins and standard library calls across the package. Update compatibility-only writer and GPU call sites. Preserve current public names until their owning phases.
- Run `pixi run build`, `pixi run test` and the package import smoke test. Compare failures against 1A. Check `pixi run check-gpu` on a supported build host.
- **Accept when** the package precompiles with warnings treated as errors and every new failure is either fixed or assigned to a specific downstream change. Do not redesign output APIs.

## Phase 2 — Storage and input contracts

**Outcome** · One reusable buffer per input publishes only initialized bytes. Readers cannot invent the amount written.

### 2A — Own the buffer and track initialized storage

- In `io/buffered.mojo`, replace manual ownership with `ManagedAllocation[Byte]`. Maintain head, end, stream position and EOF. Use checked capacity arithmetic. Compact only the live range and reacquire spans after relocation.
- Initialize FileReader storage once and the uncopied tail on growth. Use `MaybeUninit[Byte]` for other writable tails. Review each unsafe operation against its initialized prefix and lifetime.
- **Test and accept** with `tests/io/test_iostream.mojo` and allocation controls. Exercise empty, full, fragmented, compacted, grown and maximum-capacity buffers, repeated create/drop, failed initialization and moves. Compare the same live bytes before and after relocation. Check release with available tooling and report sanitizer gaps.

### 2B — Introduce one bounded Reader and ByteSink

- Update `io/readers.mojo`, `io/buffered.mojo` and custom test readers together. Use a compile-time initialization flag and `read_into(mut self, mut dst: Some[ByteSink]) raises`. Restrict access to bounded append, bulk extend, generation and dedicated I/O methods.
- Advance the visible end only on success. A zero-byte result means EOF only when space was offered. Skip full buffers and zero-length requests. Retain the old visible prefix on failure without promising source rewind.
- **Test and accept** with `tests/io/test_readers.mojo`, short custom readers and the FASTA chunked fixture. Check mixed writes, partial failures and exact fits. Reject fabricated progress, raw pointer access and an uninitialized FileHandle destination at compile time. Inspect optimized refill assembly for repeated initialization or staging copies.

### 2C — Distinguish exhaustion from checked failures

- Update `errors.mojo`, the line reader and `fastq/sources.mojo`. Replace EOF text matching at checked boundaries with structural exhaustion and typed failures. Keep absolute diagnostic positions independent of presentation numbering.
- Propagate I/O, decompression, structural and enabled validation failures through direct reads. Provide `Optional` for `while case` and reserve `False` on reusable reads for clean exhaustion. Preserve the existing bare single-reader loop policy.
- **Test and accept** with `tests/test_error_context.mojo` and `tests/io/test_line_iterator.mojo`. Distinguish clean EOF, an incomplete row and a read failure after a valid prefix. A checked traversal must report the first failure and never deliver the following row.

## Phase 3 — Borrowed FASTQ and configuration

**Outcome** · Use the real reader to prove a zero-copy record can span multiple refills, including a relocation, without exposing an invalid view.

### 3A — Establish the FastqReader surface

- Move `fastq/parser.mojo` to `fastq/reader.mojo`. Update format and root exports, callers, tests and the `recipe.yaml` smoke import. Remove `FastqParserLike` and FASTQ `ParserConfig`. Specialize directly on the concrete reader.
- Keep path construction and reader injection. Use named compile-time flags `check_ascii`, `check_quality`, `grow` defaulting to false. Runtime defaults are generic schema, 256 KiB capacity, 1 GiB maximum and 4,096 rows. Integrate `threads` in phase 5.
- **Test and accept** with `tests/fastq/test_parser.mojo` and a consumer import. Compile default and named flag forms, custom reader inference and schema overrides. Check that disabled validation stays off and schema offsets still reach records.

### 3B — Resume grouped SIMD scanning across refills

- In `fastq/scan.mojo` and `fastq/sources.mojo`, keep four-vector groups, drain newline masks in order and bound scalar tails. Store search phase and offsets relative to the record start. Resume at the first unscanned byte. Reset on each new record.
- **Test and accept** with `tests/fastq/test_fastq_parser_correctness.mojo` and integration fixtures. Split input at every byte of representative records, including CRLF and end-of-input boundaries. Force compaction and growth. Compare offsets and fields to scalar results and instrument a long fragmented record to detect rescanning.

### 3C — Tie views to live storage and check iteration

- Return immutable slices from `fastq/record.mojo` using allocation-derived public origins. Keep identifier trimming and exclusive quality ends. Eliminate untracked origin casts from advancement. Prefer structural iteration where generic reductions could retain stale rows.
- Support ordinary view loops, typed `while case`, zero-based `.enumerate(start=...)` and positional `.zip()`. Reset enumeration on resume. Advance left first and document the possible unmatched left read. Keep count matching exclusive to the paired reader.
- **Test and accept** with positive and compile-failure fixtures. Reject stale access after advancement, capacity changes or moves, duplicate mutable readers, mutation through a view and retaining reductions. Check that valid owned projections still work. Compare addresses to confirm borrowing. A malformed second record must reach the typed handler with position 2. Document bare-loop limitations.

### 3D — Correct quality bounds and close the borrowed review

- Apply the same inclusive lower and upper bounds in scalar and SIMD validation for views and owned records. Preserve diagnostic order and standalone validation. Update FASTQ examples for both iteration forms.
- **Test and accept** with `tests/fastq/test_fastq_record.mojo` and parser tests. Cover all six schemas, both bounds and adjacent bytes, native vector widths and tails, offsets 33 and 64, disabled validation and malformed late records. Recheck the borrowed suite after integrating all flags.

## Phase 4 — Owned records and reusable batches

**Outcome** · Owned data survives reader advancement. Reusable destinations have deterministic contents at EOF and after failure.

### 4A — Pack owned records and support reuse

- In `fastq/record.mojo` and `fastq/reader.mojo`, store ID, sequence and quality in a single allocation with field ends, live length and quality offset. Keep `records()`, `next_record()`, transfer, explicit copy and `read_into(record)` on the same input cursor.
- **Test and accept** with `test_fastq_record.mojo` and `test_fastq_integration.mojo` under `tests/fastq/`. Interleave views, owned reads and reuse. Verify retained records survive advancement, copies are independent, moves preserve payload addresses and stable sizes reuse storage. Reject a field slice used across replacement.

### 4B — Replace batch storage and validate every append

- In `fastq/record_batch.mojo`, use independent ID, sequence, quality and two Int64 endpoint stores. For N rows reserve 64N, 160N and 160N bytes plus N entries per endpoint store. Grow each store to `max(required, 2 * capacity)` with checked arithmetic.
- Route constructors, public additions and reader fills through the same checks. Verify equal sequence and quality lengths and matching offsets before changing stores. Expose a row through borrowed slices and materialize an independent record on request.
- **Test and accept** with `tests/fastq/test_record_batch.mojo`. Verify zero initial capacity, exact fit, oversized rows, overflow checks, uneven growth and clear/reuse. Compare all fields after relocation. Rejected insertions must preserve lengths, capacities and previous rows. Reject stale row slices after mutation.

### 4C — Define batch fill boundaries and preserve successful rows

- Implement owned `batches()`, checked `next_batch()` and `read_into(batch)`. Default to the configured row limit. Allow a per-call `max_records` override without changing subsequent reads. Treat capacity and average lengths as allocation hints only. Set the destination offset when committing the first new row.
- Read and validate the first replacement row before clearing a prefilled destination. Commit each complete row across all five stores. Raise the original typed failure with its absolute position. Keep the successful prefix accessible, with no partial failing row or stale prior rows.
- **Test and accept** in the batch and integration suites using distinct previous contents, offsets 33 and 64, and the following cases. Repeat the failure cases after a growth boundary. Include a faulting reader, then rerun the late gzip case after 5A.

| Input during this call | Checked outcome | Visible destination |
|---|---|---|
| Clean EOF before any row | `False`, including repeated calls | Previous contents and capacity unchanged |
| Failure before the first replacement | Raise | Previous contents stay visible under the delayed reset rule |
| 500 valid rows, then EOF with a larger limit | `True`, next call returns `False` | Exactly 500 rows on both calls |
| 500 valid rows, then malformed record 501 with a larger limit | Raise at 501 | Exactly the 500 complete new rows |
| Same input with limit 500 | First call succeeds, next call raises | First call never probes 501. Second call preserves the preceding batch. |

Check both endpoint counts and final endpoints, all live byte lengths, row contents, schema offset and diagnostic position. Test capacity 1,024 with limit 4,096 and capacity 8,192 with limit 512.

### 4D — Restore staging and ownership consumers

- Adapt synthetic input helpers, record hashing, pinned host staging, device transfer and download to the five logical columns. Copy live regions only. Maintain offsets and ownership across transfers. Leave the existing GPU pipeline architecture intact.
- **Test and accept** with `tests/test_record_hashing.mojo`, `tests/gpu/test_record_batch.mojo`, the CPU FASTQ suite and `pixi run check-gpu`. Compare a partially filled and a reused batch before and after transfer on a GPU host. Report cross-compilation separately from runtime success.

## Phase 5 — Compression and paired reads

**Outcome** · One path constructor selects the input route. Paired reading enforces count matching and shares a decompression budget.

### 5A — Integrate serial gzip and diagnose initialization

- Start after 2C. Reproduce the intermittent initialization failure from the Pixi zlib fixture. Check header/runtime versions, ABI layout, initialized fields, symbol resolution, stable stream address and cleanup after moves or failed construction. Repeat with the packaged library on each target.
- Keep one reusable compressed input buffer and direct output into the bounded sink. Preserve probe bytes, clear foreign pointers after calls, check signed results and distinguish member completion from source EOF. Reset for concatenated members. Select by input bytes, including files with misleading extensions.
- **Test and accept** using `tests/io/test_readers.mojo` and a new gzip regression suite. Exercise one-byte reads, split headers, empty and concatenated members, truncation after all output, CRC failure, pipes, reuse and active moves. Reproduce the 65,536-byte payload with 257, 65,536 and 65,537 byte output requests. Require an explained fix for the initialization failure and passing repeated runs before shipping.

### 5B — Wire the required parallel dependency and dispatch

- Coordinate a separate Mojo 1.3 rapidgzip-mojo release for all three platforms. Pin the compatible artifact in the workspace and distribution inputs. Require descriptor handoff and bounded direct reads. Verify native ownership and avoid two live consumers of the shared file position.
- Default `threads` to 1. Resolve zero once for eligible compressed input. Use serial streaming silently for pipes. Keep plain files on ordinary file input. Load the parallel library lazily for eligible requests above one. Warn once per affected open on native load failure and reuse the prefix serially. Propagate actual data and read failures.
- **Test and accept** in `tests/io/test_rapidgzip_reader.mojo` and FASTQ integration tests. Confirm actual route selection and byte equality for plain, compressed, joined and mislabeled files at 0, 1, 2 and 4 threads. Cover restricted CPU affinity, missing library, nonseekable input and unrelated seek errors. Verify installation separately from runtime fallback.

### 5C — Implement the paired completion contract

- Start after 3D with two memory sources. Introduce `PairedFastqReader` with direct typed pair reads and scoped iteration. Match by position only. Record the shorter side and first unmatched pair. Distinguish read failure from mismatch.
- On normal scope exit, raise a stored failure first. If joint EOF was unobserved, report incomplete traversal without reading again. Preserve body exceptions. Direct pattern matching verifies only the portion read.
- **Test and accept** in a new `tests/fastq/test_paired_reader.mojo`. Cover two empty inputs, equal and unequal lengths, different identifiers, both mismatch directions at boundaries, body errors, early return and break after the last delivered pair. Assert read counts do not increase on incomplete exit. Reject unsupported bare paired iteration.

### 5D — Join paired routing and compression

- Inspect both inputs before assigning work. Plain streams consume no budget. Give a sole eligible gzip stream the full budget. Use sequential serial reads at one. For larger budgets, split two eligible streams evenly. Proposed tie-breaker gives R1 the extra slot. Reserve one share for a compressed pipe when paired with seekable gzip.
- **Test and accept** with all four plain/compressed combinations, a real split-header pipe and a compressed mate. Check 0, 1, 2, odd and even budgets, serial fallback and one-sided corruption. Verify no independent auto-detection per mate, no double budget and correct pair positions. Distinguish requested parallelism from actual worker utilization.

## Phase 6 — Remaining formats, bindings and documentation

**Outcome** · Consumers use the new names and contracts, with migration examples for old call sites.

### 6A — Migrate delimited input

- In `io/delimited.mojo`, drain delimiter masks once per SIMD block. Return exactly one terminal empty field. Preserve existing blank-line, header and field-cap rules. Apply checked reads and origin tracking to views and owned fields.
- **Test and accept** with `tests/io/test_delimited.mojo`. Cover no delimiter, `A\tB\t`, `\t`, `A\t\t`, adjacent separators, vector edges, capacity limits, headers ending in a delimiter and alternating empty/populated last fields. Within the cap, N separators yield N+1 fields. Truly inconsistent widths still fail checked reads.

### 6B — Rename and migrate the remaining format readers

- Move format `parser.mojo` modules to `reader.mojo` and update exports and callers for `FastaReader`, `FaiReader`, `BedReader`, `Gff3Reader` and `GtfReader`. Remove FASTA ParserConfig and pass `check_ascii` directly. Keep the byte-source `Reader` trait distinct from format readers.
- **Test and accept** with the corresponding format suites, AGAT fixtures and a focused GTF test if coverage is missing. Compare valid contents, late errors, injected readers, empty input and format-specific field rules against 1A. Confirm ordinary import paths and root re-exports together.

### 6C — Migrate Python and installed packages

- Update `python/blazeseq_parser.mojo`, native type registrations, `python/blazeseq/__init__.py`, stubs, loader and wheel scripts together. Align public factories and protocols with Reader names. Keep the extension name, initialization symbol and loader consistent. Use checked reads so only clean exhaustion becomes Python iteration completion.
- Update `recipe.yaml` smoke coverage for installed exports and rapidgzip-mojo. Exercise dependency discovery without a source checkout on the import path.
- **Test and accept** with `tests/test_python_bindings.py`, wheel build/install and Conda package tests. Open plain and gzip paths through the public API, verify schema offsets and batches and assert a malformed middle record reaches Python as an exception. Verify the loaded module belongs to the installed package.

### 6D — Publish the migration guide and restore consumers

- Update README, API docs, examples, benchmarks and automation. Show the six renames, paired Reader, removal of both configuration types and the distinction between ordinary iteration and strict `while case`. Document partial batches, serial pipe handling and automatic thread selection.
- **Test and accept** by compiling an external consumer, executing migrated examples through Pixi, building docs and searching live imports for old symbols. Allow old names only in migration material or baseline fixtures. Restore package-wide CPU tests and verify no expected breakage remains unaccounted for.

## Phase 7 — Release verification

**Outcome** · Reviewers can reproduce correctness and performance checks from a clean checkout before any merge or release.

### 7A — Automate correctness and packaging checks

- Add compile-failure fixtures outside the normal `test_*.mojo` discovery pattern. Use `pixi run mojo build --emit llvm` and check the intended diagnostic alongside a positive control. A missing import, compiler crash or unrelated failure cannot satisfy a rejection test.
- Integrate the checks into the existing workflows. Record native target results for Linux x86-64, Linux ARM64 and macOS ARM64, and the existing Python wheel targets. Test actual rapidgzip loading and serial fallback. Keep GPU cross-compile and device results separate.
- **Accept when** the following checks pass on the relevant hosts. Mark unavailable checks as pending with a named environment needed to run them. The current `rtest` task selects Linux x86-64 packages by version. Adjust the selector if the version changes and exercise the matching artifacts on other targets.

| Check | Command or evidence |
|---|---|
| Package and CPU | `pixi run build`, `pixi run test`, positive and negative compilation logs |
| GPU | `pixi run check-gpu`, then `pixi run test-gpu` on a supported device |
| Documentation | `pixi run -e docs docs` in a clean checkout |
| Conda | `pixi run -e dev rtest` on Linux x86-64 and corresponding target package tests |
| Python | `pixi run -e dev test-python-wheel-build -- <platform-tag>` then `pixi run -e dev test-python-wheel-install` |

### 7B — Compare results and close the migration

- Reuse the fixtures, machine settings and flags from 1A. Run `pixi run -e benchmark` with each of `benchmark-plain`, `benchmark-gzip-single`, `benchmark-gzip`, `benchmark-throughput-validation`, `benchmark-throughput-memory` and `benchmark-fasta` where supported. Record the real decoder and worker configuration.
- Compare counts and content before timing. Report repeated runs, variation, throughput, peak memory, retained memory after destruction and reuse. Compare serial against serial and report parallel scaling separately. Investigate regressions against the agreed behavior changes.
- **Accept when** the review report links each phase to its actual commits, test results and outstanding platform gaps. Recheck a clean install and both reader examples. No unresolved data loss, lifetime failures or unexplained native initialization failures may be signed off as passing. Merge and release are separate actions.

## Phase 8 — Performance optimization

### 8A — Optimize plain FASTQ advancement and batch allocation

Profile both isolated views and a consumer compiling views, records and batches together. Compare direct FileReader and automatic path input on fixed and variable lengths. Inspect optimized assembly for per-row reader-state transfers. Keep forced inlining on scan, next_view and view advancement. Test separating the first scan from refill and bounding initial owned batch reservations. Preserve all validation, borrowing and independent reusable capacity hints.

### 8B — Repeat comparisons and document release readiness

Check counts and content, then time identical inputs with CPU affinity, warm-ups and repeated samples. Compare to the original and the 1.3 syntax port. Include two-row and 4096-row batches, allocation behavior and code size. Rerun CPU and negative controls. Report any remaining measurable regression before merge.

## Deferred work

Keep writer redesign, alternative codecs, speculative prefetch, new GPU pipelines, adaptive batch storage and unrelated package restructuring out of these commits. Revisit strict bare-loop errors only when a compiler test demonstrates that a late typed failure reaches the outer handler while normal EOF still ends the loop.

## Phase 9 — I/O and FASTQ contract checks

The follow-up review started with 9C, then returned to 9A and 9B.
See [integration results](mojo-1.3-review.md#phase-9-integration).

| Unit | Contract and acceptance check |
|---|---|
| 9A | Accept a final line at the exact buffer limit. Check EOF, growth, compaction, and repeated errors on oversized input. |
| 9B | Require the intended compiler diagnostics for stale views, conflicting mutable borrows, and invalid sink operations. |
| 9C | Keep mate readers and completion state private by convention. Test supported paired iteration, early return, break, body errors, and resumption. Direct protocol calls are outside the supported interface. |
| 9D | Preserve committed rows across failed reads. Check CRC and truncated trailers, batch boundaries, and a corrupt mate at the other mate's EOF. |
| 9E | Recheck CPU tests, public API, fragmented scans, automatic thread routing and throughput against the original build. Record host limitations separately. |

## Phase 10 — Checked writers

This phase resumes the writer work deferred during reader migration.
Throughput measurements and optimization are deferred to a separate phase.

| Review unit | Implementation | Acceptance checks |
|---|---|---|
| 10A | Replace offset-based backend writes with a borrowed span and a count. Share one checked completion loop. Buffer whole spans, drain before overflow and bypass the buffer for oversized spans. | Check empty, exact-fit and oversized writes, every short-write boundary, invalid counts and exceptions after partial progress. Count only acknowledged source bytes. |
| 10B | Scope output with a single-use generic buffer and a checked handle. Retain the first failure across formatting, flush and exit. Release storage without destructor I/O. | Check early return, body exceptions, failure during exit, stale handles, repeated entry, formatting after a failure and caller ownership of lists and files. |
| 10C | Compose a public serial gzip encoder over any backend. Use private runtime selection for paths and borrowed destinations. Validate settings before truncating a path. | Decode empty and multiblock streams independently. Check both suffix overrides, levels 0 and 9, sync flush, trailer delivery, short writes and downstream failure. |
| 10D | Migrate record serialization, synthetic generators, tests, examples and public documentation. | Compare consecutive FAI, FASTA and FASTQ output byte for byte. Run the package build, CPU suite and borrow checks. Compile an external consumer. |

Use `with open_writer(destination) as writer` by default. A path is owned
and truncated. Caller-owned files stay open and lists are appended to.
Leave borrowed destinations untouched until exit. Select gzip for a
`.gz` suffix, or request `.gzip` or `.plain` explicitly. Plain output
ignores the optional compression level. Omission selects zlib's default.
For custom destinations use `BufferedWriter(backend^)` or compose
`BufferedWriter(GzipEncoder(backend^))`.

Each record emits its own terminator. Raw bytes and strings receive no
extra separators. Only an explicit flush synchronizes gzip. Healthy exit
finishes the stream once, including on early return or a body exception.
Preserve the body exception if completion also fails. Once output fails,
stop immediately and never replay pending bytes or attempt a trailer.

## Phase 11 — GPU lifecycle and staging

Keep `FastqBatch` and its synchronous upload path available. The streaming
adapter owns two pinned slots and borrows the reader. Applications own
device work after handoff. Defer performance comparisons and optimization.

| Unit | Implementation | Acceptance checks |
|---|---|---|
| 11A | Select full, sequence, quality or sequence plus quality at compile time. Support raw bytes, DNA2 and DNA2N. | Check CPU and GPU decoding, partial words and unaligned records. Reject omitted columns, wrong encodings and invalid borrows. |
| 11B | Stage complete rows into two lazy pinned slots with a shared 32 MiB default budget split equally. Validate before committing a row. | Verify exact limits, pending rows, nonseekable input, partial prefixes, invalid symbols and retry after increasing the limit. |
| 11C | Enqueue live columns on the context stream. Record an event per slot. Grow reusable device destinations before submitting copies. | Verify retained independent batches, retry after allocation failure without rereading, early exit and terminal submission failures. |
| 11D | Decode complete batches on download and document the caller's ownership and ordering obligations. | Check raw and packed round trips, reject partial reconstruction, run CPU and hardware tests, and cross-compile the examples. |
