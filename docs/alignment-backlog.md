# Agreed SAM/BAM work backlog

This file tracks approved follow-up work. The [phase 1A parity checklist](alignment-parity.md)
tracks the active implementation sequence.

## Library-wide follow-ups

- [ ] **Review error types across BlazeSeq.** Inventory generic errors, typed
  exceptions and error codes across I/O, parsers, validation and queries.
  Define when to share a type or use a domain-specific one, how to preserve
  underlying causes and how to distinguish file, record and tag offsets.
  Check that callers can distinguish EOF, malformed input and I/O failures
  without parsing messages. Document migration and test representative paths.

## MM group parsing

Follow-up to [60ab0658](https://github.com/MoSafi2/BlazeSeq/commit/60ab0658).
Keep the single-pass delta expansion and the shared `Alignment.base_modifications()`
entry point for borrowed, retained and decoded alignments. Parse one group
at a time internally and return all owned groups eagerly. Keep borrowed
group views out of the public API.

- [x] **Represent valid groups by construction.** Use typed fundamental bases
  and strands. Represent modifications as either nonempty ordered letter codes
  or one unsigned 32-bit ChEBI ID. Prevent empty and mixed alternatives.
  Preserve the distinction between omitted, dot and question-mark status.
  Order fields as `base`, `strand`, `status`, `codes` and `positions`.
- [x] **Report structured errors.** Raise `ModificationError` with a typed
  kind and zero-based group index and byte offset in the MM value when
  available. Omit the location for tag-level failures. Cover malformed group
  headers, invalid numbers, missing terminators and positions beyond the
  stored sequence.
- [x] **Borrow the tag text during parsing.** Remove the intermediate
  `String(field.as_string())` copy while keeping the result independently owned.
  Keep packed BAM sequence access lazy.

### Acceptance checks

[test_modifications.mojo](../tests/bam/test_modifications.mojo) covers
SAM and BAM for all three representations. It checks group order, both read
orientations, multiple codes, numeric IDs, precise errors in later groups and
result lifetime after reader advancement or owner reuse. It covers missing
versus empty tags, wildcard N, case-insensitive sequence matching and rejection
of signed deltas. Compare with [the pinned noodles behavior](alignment-parity.md#mm-compatibility)
and document intentional differences.

## Phase 1 follow-ups

- [x] **R1 — Standalone MM parser.** `parse_base_modifications()` takes an MM
  value, stored sequence and required `reverse=` keyword. It validates raw
  text and byte spans with the SAM sequence rules. Generic alignments supply
  `AlignmentBases`. Both paths share the record parser and typed errors.
- [x] **R2 — Legacy modification tags.** Resolve `MM` before `Mm` and `ML` before `Ml`
  independently. Fall back only if the standard spelling is absent.
  A malformed standard tag must still raise. The private resolver supports
  both pairs. Probability decoding remains a separate task.
- [x] **R3 — MN validation.** Check the sequence length recorded in `MN`
  against stored SEQ when reading modifications. Accept absent `MN`. Reject
  malformed or mismatched lengths. Skip the length comparison for missing
  SEQ, where only groups without positions are valid.
- [ ] **R4 — Per-position modification iterator (deferred with ML).** Expose calls by stored
  sequence position. Define ordering for reverse reads, multiple codes and
  groups that report calls at the same position.
- [ ] **ML probability access (deferred with R4).** Validate optional `ML:B:C` on probability
  access. Check exact cardinality and preserve group order and interleaved
  multi-code probabilities. Distinguish missing probabilities from zero.
- [x] **R5a — Contiguous header text (B).** Borrow exact SAM text or BAM
  `l_text` bytes via `raw_text()`. Store record and reference offsets in the
  header. Keep stock dictionaries and isolate borrowed string lookup in
  `blazeseq/_dict.mojo`. Recheck the private Mojo method on compiler upgrades.
- [ ] **R5b — Reader recovery (deferred).** Revisit recovery of the underlying
  input source separately. Account for buffered read-ahead and compression
  when documenting the source position.

## Phase 1B — Coordinate operations

- [x] **Projection.** Point lookups, gap-aware pairs and lazy aligned blocks
  over the logical CIGAR on all three alignment types.
- [x] **Streaming pileup.** Checked single-source traversal, borrowed
  columns, stable file order and clipping to normalized indexed intervals.
- [x] **Focused parity checks.** See the [verification scope](alignment-parity.md#phase-1-verification)
  for tested inputs, exceptions and remaining limits.

## Phase 3 — Sequential unindexed BAM

- [ ] **Defer the choice of work and batch sizes.** The probe grouped up to four
  BGZF members (256 KiB inflated capacity). The locality tests also varied
  buffer reuse and how far inflation ran ahead, leaving the best group size open.
  Vary members per inflation job and framing pass, then records or bytes per
  field job and caller-visible batch independently. At fixed core and memory
  budgets, compare throughput, first-record latency, handoff cost and worker
  imbalance. Check split records, oversized rows and virtual offsets.

## Index ownership

- [x] **Phase 1A — Independent index (B).** Keep `Index` independently
  owned. Borrow it immutably during region selection. The resulting cursor
  borrows its reader and can continue after the index borrow ends.
- [ ] **Phase 3 — File-level resource (D).** Revisit `BamFile` for sharing
  immutable headers and indexes across workers with independent file positions,
  BGZF decoders and buffers.

## Query planning and execution

- [x] **Phase 1A — Reusable plans and convenience queries (C).** Share one
  planner between direct queries and explicit plan execution. The direct
  cursor owns its plan. Explicit execution borrows an immutable plan and
  mutably borrows the reader. Store normalized reference intervals and
  sorted, nonoverlapping virtual chunks independently of the reader and index.
- [ ] **Phase 3 — Plan partitioning (D).** Divide execution among independent
  readers. Ensure each matching record is emitted once, including records
  spanning multiple regions or BGZF blocks. Preserve file order when required.

- [ ] **High priority — Deferred research on multi-region query algorithms.**
  Planning scans every populated bin on a reference for each requested interval.
  Filtering can test every interval for each candidate record, making large panels costly.
  Review newer indexing and interval intersection algorithms before choosing a design.
  Benchmark sparse and dense queries for latency, memory use and parallel scalability.

## Index construction lifecycle

- [x] **Phase 1A — Dedicated and incremental construction (D).** Implement
  `Index.build(path)` using the same incremental `IndexBuilder` exposed
  to callers. Initialize from the header, accept an alignment and explicit
  start and end virtual offsets in `add()`, and consume the builder in
  `finish()`. Validate coordinate order and offset continuity. Support a
  forward-only source when it can report BGZF virtual offsets.
- [x] **Phase 1A — Shared binning.** Separate private binning logic from
  record extraction. BAM and BGZF SAM now share the index parser, builder,
  query planner and cursor with a shared public IndexBuilder.

The reader-integrated indexing adapter (point 3, option C) was rejected.
