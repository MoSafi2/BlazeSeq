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
- [ ] **R5 — Raw headers and reader recovery.** Review access to original
  header bytes and recovery of the underlying input source. Account for
  buffered read-ahead and compression when documenting the source position.
