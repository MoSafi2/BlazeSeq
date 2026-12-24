# Phase 1 — synchronous SAM and BAM reading

See the [agreed SAM/BAM work backlog](alignment-backlog.md) for approved follow-ups.

The comparison uses [noodles-sam 0.96.0](https://docs.rs/crate/noodles-sam/0.96.0/source/src/),
[noodles-bam 0.101.0](https://docs.rs/crate/noodles-bam/0.101.0/source/src/)
and [noodles-csi 0.65.0](https://docs.rs/crate/noodles-csi/0.65.0/source/src/).
The [test lockfile](../tests/alignments/readers/Cargo.lock) pins these versions.
Paths in the first column are relative to the relevant crate's src directory.
Test paths are relative to [tests](../tests). Existing coverage establishes
specific cases. Full differential coverage is still open.

## Phase 1A — Record operations

| noodles source and operation | BlazeSeq | Evidence or remaining acceptance test |
|---|---|---|
| Both io/reader.rs, read_header and read_record | SamReader and BamReader, next_view, next_record, read_into | sam/test_reader, bam/test_reader, bam/test_boundaries. Test EOF separately from corruption and retain the previous owner on either outcome. |
| SAM alignment/record.rs, core fields | SamView, SamRecord, BamView, BamRecord and DecodedAlignment implement Alignment. Encoded BAM reads check layout, then validate individual fields on access. Decoded reads validate the whole row | bam/test_fields runs generic consumers over SAM, BAM, retained records and decoded owners. generic_decoded_stale checks invalidation on reuse. |
| SAM alignment/record/flags.rs | AlignmentFlags, twelve named masks and predicates, contains, intersects, bitwise operations | sam/test_reader and bam/test_fields cover the standard bits. BlazeSeq retains reserved bits. |
| SAM alignment/record/cigar.rs | CigarOperations, query_length, reference_span, decode_into | bam/test_cigar covers all nine operations, empty fields and logical long CIGARs. The record comparator checks logical long CIGARs against noodles and HTSlib. |
| SAM alignment/record/sequence.rs and quality_scores.rs | Iteration and decode_into on sequence and quality | bam/test_fields covers retained and borrowed rows, missing fields, odd lengths, Phred limits and stored orientation. |
| SAM alignment/record/data.rs | tags, tag, typed access and borrowed arrays | [Deferred checks](../tests/bam/test_deferred.mojo) apply to views and encoded owners. bam/test_deferred checks error timing and rollback. bam/test_tags covers native fields and decoded scalar, text, hex and array values for all seven array subtypes. |
| SAM alignment/record_buf.rs and both io/reader.rs, read_record_buf and record_bufs | DecodedAlignment, read_into, next_decoded, decoded_records | bam/test_decoded covers ownership after reader destruction, storage reuse, EOF, failures, long CIGARs and indexed queries. Compile-failure tests check stale sequence and array borrows. |
| SAM record/data/field/value/base_modifications.rs | Alignment.base_modifications, parse_base_modifications and BaseModificationGroup | bam/test_modifications covers ordered MM groups, strands, skipped-base status, multiple codes, ChEBI IDs, reverse reads, missing and malformed tags and invalid positions. |
| SAM header.rs and header/record | AlignmentHeader metadata, ordered collections, field lookup and byte access | bam/test_header and sam/test_reader cover dictionaries, version-dependent repeated keys, duplicate IDs, missing fields, ordered comments and invalid UTF-8. |
| SAM header/programs.rs | program_roots and program_leaves | bam/test_header covers forward links, branching, leaf order, missing links and cycles. program_leaf_stale checks the list of borrowed records. |
| Both io/reader/builder.rs and io/reader.rs | Paths and injected sources, checked reads and convenience loops | bam/test_positioning covers decoded BAM injection, byte and virtual offsets, forward-only BGZF and seek constraints. Source recovery remains deferred. |

## Index operations

| noodles source and operation | BlazeSeq | Evidence or remaining acceptance test |
|---|---|---|
| BAM io/indexed_reader.rs | Index.discover, plan, BamReader.query, execute, query_unmapped, tell and seek | bam/test_index covers BAI, CSI, placed unmapped rows, unplaced tails, empty intervals, seeks and multi-region unions. See the additional metadata and coordinate checks below. |
| CSI binning_index/index/reference_sequence/metadata.rs | Index.metadata and unplaced_count | bam/test_index checks both counts and seekable bounds, high unsigned counts, absent metadata, invalid IDs and malformed pseudo-bins. |
| BAM fs/index.rs and index/indexer.rs | Index.build and IndexBuilder | bam/test_build_index covers sort order, tied positions, empty references, unplaced tails, truncation, forward-only sources, virtual offset continuity, cross-member records and the BAI/CSI boundary. Construction is in memory only. |
| SAM fs/index.rs and io/indexed_reader.rs | Index.build, IndexBuilder, discover, plan, SamReader.open_bgzf, tell, seek, query, query_many, query_unmapped and execute | sam/test_index compares in-memory BAI and CSI with samtools 1.25 sidecars and noodles-sam 0.96.0 CSI. bam/test_positioning covers split records, CRLF, missing final newline, empty inputs, unplaced tails and references beyond the BAI limit. |

### Multi-region traversal

Index loading and construction sort populated bin descriptors by number.
The planner clips candidate chunks using BAI linear offsets or CSI lower
offsets and the first chunk of a bin strictly to the right of the interval.
Missing bounds leave the corresponding end open. In-memory CSI indexes
have no stored lower offsets.

Indexed queries require coordinate-sorted input and a matching index.
Merged chunks retain the last interval that can require them. Once the
cursor passes that interval, it skips the unread tail and any subsequent
expired chunks. Binary search can reposition the interval cursor for a
backward jump among rows already read. It cannot recover skipped rows
from unsorted input. Use a sequential traversal for such files.

For indexed BAM and BGZF SAM, chunks spanning less than two compressed
input groups (256 KiB) inflate synchronously. Larger chunks can use the
configured workers. The feeder pauses after the last requested member.
A subsequent sequential read can continue past that boundary. The hint
limits speculative inflation, while the underlying byte reader may buffer
additional compressed data.

## Comparison rules

- Convert noodles one-based positions to zero-based starts. A nonempty
  reference span has the same numeric inclusive one-based end and exclusive
  zero-based end. Compare span and placement separately for zero-span rows.
  BlazeSeq uses overlap_end for the minimum one-base interval and returns
  no alignment_end for unmapped or missing-CIGAR rows.
- Compare logical CIGARs and integer values. Track physical CG retention,
  integer widths and raw tag payloads separately. DecodedAlignment drops a CG tag only when it supplies the logical BAM CIGAR.
- Use checked reads in differential tests. Convenience loops diagnose and
  stop on malformed input. Never count that stop as clean EOF.
- An indexed cursor checks that the last byte of each row precedes the
  exclusive end of the selected chunk. This accepts both BGZF encodings
  of a member boundary and catches rows crossing the end, including a final
  SAM row without a newline. After a read or matching error the cursor
  stops. Drop it and start a fresh query to seek again. This check cannot
  establish that a sidecar belongs to a particular file.
- Index metadata is optional. Missing counts remain unknown. Placed
  unmapped records contribute to a reference's unmapped count. The
  unplaced tail is counted separately.

## MM compatibility

- Like `BaseModifications::parse`, `parse_base_modifications` accepts a
  standalone MM value. Supply the stored sequence and the required
  `reverse=` keyword. Tests cover raw text, ASCII spans and generic alignment
  sequences. Compile-failure fixtures reject quality fields and omitted
  orientation.

- The noodles-sam 0.96.0 parser and BlazeSeq both return stored sequence indices
  in tag order. For `C+mh?,0,1;`, the forward sequence `ACCCGT` gives
  `[1, 3]` and its reverse complement `ACGGGT` gives `[4, 2]` with flag 0x10.
- BlazeSeq follows the [SAM tags specification](https://samtools.github.io/hts-specs/SAMtags.pdf)
  for wildcard `N` groups. The pinned noodles parser rejects `N+n,0;` on
  `ACCCGT` because it looks for a literal N. BlazeSeq returns `[0]`.
  BlazeSeq also matches lowercase sequence calls case-insensitively.
- U and T match either base in stored sequence, including packed BAM where
  U has no separate encoding. The group retains its original fundamental
  base. Pinned noodles matches U literally on forward reads.
- Letter codes preserve case, order and duplicates. Numeric ChEBI IDs span
  the full `UInt32` range, including zero, as in noodles. HTSlib 1.25 uses a
  signed representation and rejects IDs above 2147483647.
- Deltas accept leading zeros. BlazeSeq follows the unsigned decimal grammar
  and rejects both signs. The pinned noodles parser and HTSlib 1.25 accept
  an explicit plus sign.
- As in HTSlib 1.25, `MM` takes precedence over legacy `Mm` regardless
  of field order. An empty or malformed `MM` never triggers fallback.
- After checking the MM type, BlazeSeq checks optional `MN` against stored
  SEQ length before parsing groups. With missing SEQ, both BlazeSeq and
  HTSlib 1.25 skip the length comparison. BlazeSeq still rejects negative
  and non-integer MN values. ML probabilities remain separate.

## Header compatibility

- BlazeSeq retains the entire SAM header or BAM text payload during eager
  validation. Unlike the noodles streaming header reader, `raw_text()` is
  available after construction and includes BAM padding. The binary dictionary
  is separate from the returned bytes. `bam/test_header` covers mixed endings,
  missing terminators, padding, binary-only references and borrowed lookups.
  Only trailing NUL bytes count as BAM header padding. An embedded NUL
  followed by more text raises a header error.

- Like noodles, use the first VN to select the duplicate-key policy.
  Before 1.6 the last value wins. Raw iteration preserves every occurrence.
- BlazeSeq also accepts bare `@CO` as an empty comment for compatibility
  with existing inputs. noodles requires a tab after the prefix.
- BlazeSeq requires printable ASCII identifiers and limits reference
  lengths to 2147483647. Reference names cannot begin with `*` or `=`.
  SAM handles the missing marker and the RNEXT shorthand before lookup.
  Free-form field and comment bytes remain accessible
  even if UTF-8 conversion fails.
- A binary-only BAM dictionary populates `references()` without inventing
  text records. Program graph validation runs on `program_leaves()`.

## Phase 1B — Coordinate operations

- [Projection](../blazeseq/alignment/projection.mojo) uses the consumption
  rules in [SAM v1 §1.4](https://samtools.github.io/hts-specs/SAMv1.pdf).
  As in [rust-htslib](https://docs.rs/rust-htslib/latest/rust_htslib/bam/ext/trait.BamRecordExtensions.html),
  callers can traverse paired bases or include gaps. A block preserves a
  single M, = or X run. Point lookups scan operations from the start.
- [Pileup](../blazeseq/alignment/pileup.mojo) follows the single-source
  [HTSlib 1.25 traversal](https://github.com/samtools/htslib/blob/1.25/sam.c).
  The stream owns its source, one pending alignment and reusable record
  slots with decoded CIGAR operations. Each slot advances from the last
  operation visited. Columns borrow slots and retain input order. Memory
  tracks peak slot count and retained capacities. There is no depth cap.
- D and N both contribute to column size. HTSlib sets is_del on N as well.
  BlazeSeq distinguishes is_deletion() from is_refskip() and returns no
  query offset for either. The comparator normalizes HTSlib's gap offsets
  to -1. Base and quality absence use 0 and 255 in the comparison stream.
- Queries clip **columns** to the normalized union. Record queries still
  return complete overlapping records. Alignment heads and tails remain
  relative to the original record. Mapped reads need dictionary IDs and
  positions. Mapped records with zero reference span emit no columns.

## Phase 1 verification

Run `pixi run alignment-build` then `pixi run alignment-diff` for the
[repeatable comparison](../tests/alignments/README.md).
The eight pileup fixtures produced 125,614 ordered entries. The default
record suite includes both 65,535 inline CIGAR operations and 65,536
logical operations encoded via CG. The query suite compared 119 selections.
Mojo tests separately check high depth, indexed clipping, order violations,
absent data and invalidated borrows.

Additional checks at Phase 1 review used temporary inputs outside the tree.

| Input | Check |
| --- | --- |
| HG00096 chr11, samtools 1.25 subsample fraction 0.00015 and seed 38 | 981 records, 94,604 pileup entries |
| PacificBiosciences/pbbam `tests/data/long_reads.bam`, Git blob `cdbeb5eaa8129b65cb703020c9029fe8a162ae81` | 100 unaligned reads up to 69,400 bases, compared on five read paths against HTSlib and noodles |
| `long-cigar-1.7.bam`, blob `480c7763b637a0929585c51b26186d198fc66600` | 457,350 stored bases, 497,223 pileup entries |
| `refskip.bam`, blob `47804a0456fdd3d3e375cef532f5d417770944f1` | 5 records, 25,734 pileup entries |
| `dataset/bam_mapping.bam`, blob `2d4ae7b5dc048b703af21522435987a8f89a396b` | HTSlib accepted VN 1.3.1. BlazeSeq and noodles rejected it. Changing only @HD VN to 1.3 in a separate copy allowed comparison of 115 records and 59,907 entries. |
| Generated SAM, 1,500 mapped records, mixed CIGARs and flags | 73,413 pileup entries |
| BAI and CSI with and without optional metadata bins and trailing counts, plus in-memory builds | 54 ordered name comparisons against samtools including a 2,147,483,647-base reference and the unplaced tail |
| Reconstructed header records in nine BAMs | 134 lines matched samtools view -H --no-PG |
| MM positions and rejected cases | 120 outcomes matched the pinned noodles parser on the shared subset |

The comparisons cover selected fields and fixtures. They do not establish
identical acceptance of arbitrary malformed input, physical encoding or
command-level mpileup parity. Modification iteration, ML and source recovery
remain deferred. BAQ, mate correction, multi-sample pileup, writing, editing
and asynchronous runtimes are outside this scope.
