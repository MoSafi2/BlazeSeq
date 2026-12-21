# Agreed SAM/BAM work backlog

This file tracks approved follow-up work. The [phase 1A parity checklist](alignment-parity.md)
tracks the active implementation sequence.

## MM group parsing

Open follow-up to [60ab0658](https://github.com/MoSafi2/BlazeSeq/commit/60ab0658).
Keep the single-pass delta expansion and the shared `Alignment.base_modifications()`
entry point for borrowed, retained and decoded alignments.

- [ ] **Represent valid groups by construction.** Use typed fundamental bases
  and strands. Represent modifications as either nonempty ordered letter codes
  or one unsigned 32-bit ChEBI ID. Prevent empty and mixed alternatives.
  Preserve the distinction between omitted, dot and question-mark status.
- [ ] **Report structured errors.** Identify the error kind, group index and
  byte offset in the MM value. Cover malformed group headers, invalid numbers,
  missing terminators and positions beyond the stored sequence.
- [ ] **Borrow the tag text during parsing.** Remove the intermediate
  `String(field.as_string())` copy while keeping the result independently owned.
  Keep packed BAM sequence access lazy.

### Acceptance checks

Extend [test_modifications.mojo](../tests/bam/test_modifications.mojo) across
SAM and BAM for all three representations. Verify group order, both read
orientations, multiple codes, numeric IDs, precise errors in later groups and
result lifetime after reader advancement or owner reuse. Preserve missing
versus empty tags, wildcard N, case-insensitive sequence matching and rejection
of signed deltas. Compare with [the pinned noodles behavior](alignment-parity.md#mm-compatibility)
and document intentional differences.

## Phase 1 follow-ups

- [ ] **R1 — Standalone MM parser.** Accept MM text, sequence and read
  orientation independently of a record. Share parsing and error handling
  with `Alignment.base_modifications()`.
- [ ] **R2 — Legacy modification tags.** Support `Mm` and `Ml`. Document and
  test how to handle records containing both legacy and standard spellings.
- [ ] **R3 — MN validation.** Check the sequence length recorded in `MN`
  against stored SEQ. Cover absent, matching, mismatched and malformed tags.
- [ ] **R4 — Per-position modification iterator.** Expose calls by stored
  sequence position. Define ordering for reverse reads, multiple codes and
  groups that report calls at the same position.
- [x] **R5a — Contiguous header text (B).** Borrow exact SAM text or BAM
  `l_text` bytes via `raw_text()`. Store record and reference offsets in the
  header. Keep stock dictionaries and isolate borrowed string lookup in
  `blazeseq/_dict.mojo`. Recheck the private Mojo method on compiler upgrades.
- [ ] **R5b — Reader recovery (deferred).** Revisit recovery of the underlying
  input source separately. Account for buffered read-ahead and compression
  when documenting the source position.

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
