# Phase 2 · Sequential SAM and BAM readers

**Current API.** [Encoded BAM reads check field bounds](../benchmark/alignments/suite/deferred-validation.md).
`AlignmentView` and `AlignmentRecord` check indexed BAM scores and operations
individually. Ordinary loops check the entire field first. Cursors check
incrementally. `row.validate()` and `DecodedAlignment` check the whole row.
On x86-64 the BAM view occupies 64 bytes and its owner 56 bytes, excluding
heap storage. The SAM view and owner remain 208 and 200 bytes. The latest
[measurements](../benchmark/alignments/suite/compact-layout.md) cover both
pre-inflated and compressed BAM, plus plain SAM.

The four physical BAM offsets in `_BamBounds` use `UInt32`. The reader
computes the offsets in `Int` and verifies they fit inside a body of at most
2³¹ − 1 bytes before narrowing. Header and retained-name offsets still use
`Int`. CIGAR sums and placeholder comparisons also use `Int`.

Checked quality and CIGAR borrows specialize on the input encoding.
SAM quality has a Phred+33 offset. BAM and decoded scores are already
numeric. A checked CIGAR iterator walks either packed words or variable-width
text. Generic callers keep the same `Alignment` operations.

The inline size is independent of alignment. In a tightly packed array of
56-byte owners aligned to 8 bytes, only two of every eight start offsets
(0 and 8 modulo 64) put the entire descriptor in one 64-byte cache line.
Phase 3 must account for the actual stride, payload and placement.

The sections below describe the earlier Phase 2 measurements.

The original Phase 2 measurements below used eager validation. The baseline is
[`61fa4a26`](https://github.com/MoSafi2/BlazeSeq/commit/61fa4a266d39072e9967500b073dda7b14b63832).
Across four BAM inputs on one core, the
[Phase 2 reader](https://github.com/MoSafi2/BlazeSeq/commit/76ead59cac7bf7fbc46295960a5ed27fe0205a79)
reduced elapsed time for reusable full decoding by **29–41%**. The HiFi
checked scan was effectively unchanged. The largest savings came after framing.

## 2A · Representation and ownership

| Mojo type | Before (bytes) | Phase 2 (bytes) | Storage and lifetime |
|---|---:|---:|---|
| `_Layout` | 208 | 176 | Record-relative ranges, reference locations, CIGAR statistics and scalar fields |
| `AlignmentView` | 240 | 208 | Layout plus two borrowed spans. BAM names can point into the header. |
| `AlignmentRecord` | 232 | 200 | Layout plus one owned list. Encoded fields stay lazy. |
| `DecodedAlignment` | 472 | 416 | Names, bases, numeric scores, operations and typed tags in reusable lists |
| `_Entry` | 32 | 24 | One decoded tag, including key, type and optional subtype |
| `_TagStore` | 216 | 216 | Entry and text lists plus seven typed array pools |

Measured with `size_of` on x86-64, Mojo 1.3.0. These are inline sizes. The
layout is included in the first two public types, and the tag store in the
decoded owner. List allocations are additional. For ten scalar tags the
used entry payload falls from 320 to 240 bytes and 30 metadata bytes leave
the text list. List capacity and allocator overhead can differ.

- [Shared scalar fields](../blazeseq/alignment/record.mojo) use a 32-byte
  `_Core`. Positions and TLEN fit signed 32 bits after validation. Reference
  IDs, slice endpoints, CIGAR sums and alignment ends stay machine-sized.
  All three representations project missing values to `Optional` on access.
- Keep `List[Byte]` for binary records and reusable field buffers. Borrow
  ASCII names with `StringSpan`. `BString` has 32-bit sizes and manually
  managed memory. It adds no encoding guarantee here.
- Retained BAM owners copy resolved reference names. Equal source slices
  share a single copy for RNAME and RNEXT. This also covers SAM `=` during
  materialization. Two unresolved SAM names can both have ID −1 and still
  be different. The test uses `left` and `right` to guard this distinction.

## 2B · Framing and position

```text
BamReader.next_view()                        SamReader.next_view()
  │                                            │
  ├─ _next_body()                              ├─ LineIterator.read_line()
  │  read length, bound size, take body        │  handle refill and CRLF
  │  _refill() only for insufficient bytes     │
  └─ decode(body, header)                      └─ scan(line, header, policy)
                    ╲                         ╱
                checked layout + tag state
                              │
                        AlignmentView
                      ╱               ╲
       AlignmentRecord.replace    DecodedAlignment.replace
          retain tag state          validate, then write
```

[BAM framing](../blazeseq/bam/reader.mojo) reads the four-byte length
separately. A body exactly at `max_capacity` fits. A partial length or body
raises. Clean exhaustion before the next length returns `None`. Complete
bodies borrow the current decoded buffer. Split data is compacted and
extended in that buffer with geometric growth as bytes arrive. A large
declared length alone cannot force allocation of the entire body.

BGZF still copies verified bytes into the decoded buffer. Growth may copy
an incomplete body again. The reader publishes at most one nonempty BGZF
member per refill, so `tell()` can subtract unread bytes from that member.
A future multi-member input window must track each member's file offset.
The [framing benchmark](../benchmark/alignments/stages.mojo) now calls
the production framer directly.

## 2C–2E · Validation, decoding and reuse

| Decision | Implementation and guarantee |
|---|---|
| Validate mandatory fields before publishing | Complete spans and the immutable header feed [BAM decode](../blazeseq/bam/decode.mojo) or [SAM scan](../blazeseq/sam/scan.mojo). Reader code records the start position before framing. EOF and parse failures leave the destination unchanged. |
| Vectorize text scans | SAM checks printable bytes and locates the first delimiter with `pack_bits` and trailing-zero count. It ignores later lanes in that vector. Sequence validation folds ASCII case and accepts `=` and `.`. Loads stay inside complete vectors, followed by scalar tails. |
| Reduce CIGAR work | SAM accumulates and bounds each operation length while scanning digits. All representations reuse validated query and reference spans. Decoded CIGAR bulk access copies its operation span. Long-CIGAR expansion keeps physical CG on encoded rows and removes only a consumed placeholder tag on decoded rows. |
| Specialize bulk fields | [Sequence and quality](../blazeseq/alignment/fields.mojo) use bulk copies for ASCII and numeric inputs. A 512-byte compile-time table maps a BAM byte to two ASCII lanes. The last odd base ignores padding. SAM subtracts 33 in vectors. Individual access remains lazy. |
| Validate keys per tag section | A compile-time byte table indexes the 52-word duplicate set. The first position accepts letters and the second also accepts digits. Empty tag ranges bypass the set. [Borrowed tags](../blazeseq/alignment/tags.mojo) use bounded delimiter searches. |
| Keep typed storage independent | [Decoded tags](../blazeseq/alignment/decoded_tags.mojo) store scalar bits or a pool offset in one word. Only Z/H payloads enter the text list. A tag borrows the store by index. Mojo tracks the origins of both name and payload. |
| Bound array copying | For checked BAM B arrays, little-endian targets copy bytes from potentially unaligned input into a resized, aligned typed list. Text and other byte orders use element conversion. A subtype mismatch leaves the destination intact. |
| Control code generation | Inline the small framing checks, tag iterator and tag append. Keep refill and the seven array conversions out of line. Specialize borrowed tag encoding at compile time. Retained encoded records select the encoding at runtime. |

The decoded path still traverses checked tag boundaries and CIGAR data to
construct its output. This keeps the checked view free of per-tag offset lists and
staging owners. Fusing writes into validation would need
a rollback mechanism or separate temporary storage to preserve the caller's
previous record on a late error. No unchecked public fast path was added.

## 2F · Measurements

For the three-reader comparison on these same inputs, see
[Phase 2 against HTSlib and noodles](../benchmark/alignments/suite/phase2-peers.md).
The [BAM scan profile](../benchmark/alignments/suite/phase2-scan/README.md)
breaks down BGZF delivery, framing, checks and memory. The
[validation matrix](../benchmark/alignments/suite/validation-matrix.md)
compares rejection during native scans, field access and full decoding.
The paired trials below measure the effect of changes within BlazeSeq.

[Paired trials](../benchmark/alignments/suite/phase2.csv) on Linux x86-64,
Core i7-13700K, pinned to logical CPU 8, one worker, Mojo 1.3.0
(`421b1046`), Pixi libdeflate 1.27. Warm files, one warm-up and five
measured rounds per case, randomized order within each pair (seed 67).
The CPU was shared with the host. Whole-process measurements include
open, header, EOF and teardown. Each cell shows baseline → Phase 2.
Percentages are changes in median elapsed time. MAD is median absolute
deviation across the five Phase 2 trials.

| Input | Records | Checked scan (s) | Full decode (s) | Full CPU (s) | Full MAD (ms) |
|---|---:|---:|---:|---:|---:|
| HG00096 chr11 | 6,412,020 | 2.589 → 2.249 (-13.2%) | 4.824 → 2.862 (-40.7%) | 4.820 → 2.858 | 2.1 |
| GIAB HiFi prefix | 26,297 | 0.652 → 0.651 (-0.1%) | 0.987 → 0.699 (-29.1%) | 0.983 → 0.695 | 1.0 |
| ENCODE long RNA | 554,208 | 0.488 → 0.457 (-6.4%) | 0.963 → 0.609 (-36.7%) | 0.960 → 0.606 | 2.7 |
| ONT 5mC control | 161,955 | 0.158 → 0.143 (-9.1%) | 0.307 → 0.193 (-37.3%) | 0.304 → 0.189 | 0.2 |
| HG00096 SAM prefix | 1,000,000 | 0.429 → 0.244 (-43.1%) | 0.776 → 0.337 (-56.6%) | 0.773 → 0.334 | 0.4 |
| Same prefix as BAM | 1,000,000 | 0.407 → 0.357 (-12.4%) | 0.758 → 0.450 (-40.6%) | 0.755 → 0.447 | 0.9 |

A scan counts validated `next_view()` results. Full decode reuses a
`DecodedAlignment` via `read_into` and sums base, quality, logical CIGAR
operation and tag counts. The HiFi scan difference is smaller than the
1.6 ms scan MAD. Median full-decode peak RSS changed by less than 0.1 MiB
per input. The smaller inline layout matters most when retaining many
records, which this one-owner workload does not measure.

### Stage costs on the same one million records

The inflated BAM stream was prepared outside timing. At one million
records, milliseconds per pass equal nanoseconds per record numerically.
Every field row includes the checked read. These times overlap.

| Workload | Before (ns/record) | Phase 2 (ns/record) | Phase 2 MAD (ns/record) |
|---|---:|---:|---:|
| `frame` | 44.0 | 43.4 | 0.5 |
| `checked` | 165.2 | 112.9 | 0.4 |
| `encoded` | 178.2 | 120.4 | 0.3 |
| `bases` | 225.2 | 123.8 | 0.7 |
| `scores` | 203.0 | 118.8 | 0.4 |
| `cigar` | 170.7 | 119.4 | 0.7 |
| `walk` | 249.0 | 139.6 | 0.5 |
| `tags` | 417.8 | 181.2 | 0.5 |
| `full` | 509.9 | 210.4 | 1.0 |

- Checked validation beyond framing fell from about 121 to 70 ns/record.
  Framing itself changed by only 0.6 ns/record, close to the observed spread.
- The additional cost of decoding into the reusable owner fell from
  345 to 97 ns/record. The standalone tag walk and store above a checked
  read fell from 253 to 68 ns/record. Differences of medians are workload
  estimates. They do not isolate individual compiler optimizations.
- For Phase 3, the prefix gives a first estimate of the change in work
  distribution. On the same BAM, full minus scan fell from 351 to
  94 ns/record. Reusing the old field weight would overstate that increment
  by roughly 3.7×. Recalibrate on the target machine and output mode.

### First checked record

The [open probe](../benchmark/alignments/first_view.mojo) measures from
reader construction through the first checked view within an already
running process. Five randomized pairs, 32 opens per process, first
discarded. The [per-process medians](../benchmark/alignments/suite/phase2-open.csv)
give the following median of medians in µs.

| HG00096 BAM | HiFi | Long RNA | ONT | HG00096 SAM |
|---:|---:|---:|---:|---:|
| 93.9 → 91.3 | 153.4 → 151.3 | 51.0 → 51.2 | 79.3 → 78.4 | 27.6 → 26.3 |

These are warm-open checks. Variation between processes limits conclusions
about small differences. Cold storage, worker startup and tail latency under
contention were outside this run.

## Verification

| Check | Result |
|---|---|
| `pixi run test` | 729 tests with assertions and warnings as errors |
| `pixi run check-borrows` | 63 expected compile failures, checked against their primary diagnostics |
| `pixi run check-readers` | Reader diagnostics and gzip corruption checks passed in both configurations |
| `pixi run alignment-test` | 10 comparison harness tests |
| `pixi run alignment-diff` | 164 logical records, 1,548 tags, 119 indexed queries, 125,614 pileup entries and six malformed cases. All five BlazeSeq paths rejected every malformed input. HTSlib accepted the invalid numeric tag. |
| Generated rich records | 100,000 rows and 1,200,000 tags **per encoding** for SAM, BGZF SAM and BAM. All five paths matched HTSlib 1.25 and noodles-bam 0.101.0 / noodles-sam 0.96.0. |
| Real inputs | Whole-input counts and full-decode aggregates matched noodles on all six timed inputs. HTSlib matched the four source BAMs and SAM prefix. The re-encoded BAM had identical totals to that prefix. |

The [logical comparison](../benchmark/alignments/suite/README.md#correctness)
also covered samtools 1.25 subsamples (seed 67) of chr11 (0.002, 12,886
rows, both BAM and SAM), RNA (0.01, 5,501 rows) and ONT (0.02, 3,285 rows).
All five paths matched both references.

**HiFi exception.** The 0.02 sample contained 535 records, 6,237 tags
and 85 negative infinities in float arrays. The noodles SAM formatter
rejected a nonfinite value, so the seven-way text comparison failed.
The five BlazeSeq paths matched HTSlib on the entire sample. A separate
direct comparison of noodles `RecordBuf` with `DecodedAlignment` matched
row numbers, tag names, array lengths and all float32 bits for 1,605
scalars and 8,814 elements across 1,070 arrays. The failed text comparison
remains a limitation of that harness.

The [new regression cases](../tests/bam/test_materialization.mojo) exercise
all 256 packed pairs, odd padding, SAM vector edges, all 3,224 legal keys,
late duplicates, unaligned arrays, scalar and array bit patterns, same and
distinct reference names, signed bounds and a 135,038-byte body exactly at
the limit. The record spans seven BGZF members including its length word.
The test seeks back and checks the next virtual offset. Two compile-failure
fixtures cover stale tag names and text after owner replacement.

## Phase 3 boundary

1. Keep ordered framing and diagnostics. Schedule independent validation and
   materialization only over stable complete records and a live header.
   Pointers borrowed from the current reader cannot cross its next refill.
2. Keep track of input bytes, split-body storage and retained output bytes
   separately. Enforce progress for a single large record and publish the
   earliest error in stream order.
3. Refit worker costs on these Mojo paths before selecting a shared or
   dedicated layout. Field processing now consumes a smaller share of the measured time.
   The [four sizing decisions](alignment-backlog.md#phase-3--sequential-unindexed-bam)
   remain open. No new worker pool, public batch API, scheduling policy
   or NUMA rule was introduced.

## Reproduction notes

Use the [suite setup and build instructions](../benchmark/alignments/suite/README.md).
Build each revision's `suite/blaze.mojo` and `stages.mojo` with
`pixi run mojo build --Werror -I .` in its own tree. Use the Phase 2
`first_view.mojo` source with each revision. Select the same Pixi libdeflate
with `LD_LIBRARY_PATH="$PWD/.pixi/envs/default/lib"` on Linux. For each
pair run the suite's `measure` wrapper on CPU 8, one child at a time,
passing `path mode 1` to the public driver or `path mode` to the stage
driver. The CSV lists the actual timed order. `hg.raw` is the inflated
prefix. Record counts, field totals and stage identities were checked
separately from elapsed time.

```bash
s=.pixi/alignment-suite/samtools-1.25/samtools
"$s" head -n 1000000 chr11.bam > hg.sam
"$s" view --no-PG -b hg.sam -o hg.bam
gzip -dc hg.bam > hg.raw
```

| Local name | Input | SHA-256 |
|---|---|---|
| `chr11.bam` | [1000G · chr11](https://1000genomes.s3.amazonaws.com/phase3/data/HG00096/alignment/HG00096.chrom11.ILLUMINA.bwa.GBR.low_coverage.20120522.bam) | `718f74b48fd739c9305bbf6c3d4b29ef3c9d62fcb1c16eaae61dbfd0c5db60d5` |
| `ontmod.bam` | [ONT · 5mC control](https://ont-open-data.s3.amazonaws.com/modbase-validation_2024.10/basecalls/5mC_rep1.bam) | `47895ba6019e4d2876290df8070cb8b76093283d37fbf1f1f6ae838c07cc43f8` |
| `hifi.bam` | [GIAB · HiFi prefix](https://giab.s3.amazonaws.com/data/AshkenazimTrio/HG002_NA24385_son/PacBio_CCS_15kb/GRCh38_no_alt_analysis/HG002.15kb.Sequel.pbmm2.GRCh38.whatshap.haplotag.RTG.10x.trio.bam) | `445a1d4902a4cb13364ce8bd34bde32329af4fa74c1bf66dd1115fe54c5cd4b6` |
| `rna.bam` | [ENCODE · long RNA](https://www.encodeproject.org/files/ENCFF692FCS/@@download/ENCFF692FCS.bam) | `d1fe234e1d0e89d88c7ac65ebe6eb76960afedd3994084acecc79c24c058174f` |
| `hg.sam` | First million chr11 records | `9bded57ec8a9237b1ca2cda65374b113ad14a2b3124f7e04d64f80e47d6119b5` |
| `hg.bam` | Re-encoded prefix | `04dc4b2788b4b3f1861bb54e953912049637cf9db3a9b39f9492f19d69c1b9a6` |
| `hg.raw` | 363,323,065 inflated bytes | `2d98c6dcd652b46cf906d7914bed3ce97362feba5dbc4cc35b0ccdbf743f2de4` |

The HiFi sample retains the first 268,403,736 bytes of the upstream BAM
at a complete record boundary, followed by a standard 28-byte BGZF EOF
member. The other three source BAMs are complete objects.
