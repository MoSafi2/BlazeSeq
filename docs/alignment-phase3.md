# Phase 3 · Parallel reading of sequential BAM

**Implementation notes · 22 December 2026 · baseline · [BlazeSeq c8f5447a](https://github.com/MoSafi2/BlazeSeq/commit/c8f5447a3f55900b4d2cd66e4e625a43b307d346)**

**Architecture frozen · 22 December 2026.** [73576d79](https://github.com/MoSafi2/BlazeSeq/commit/73576d79)
is the baseline for sequential BAM. Keep the grouped feeder, shared worker
pool, caller-side framing and [recycled storage](#batch-storage-recycling).
Use the [six workflows](../benchmark/alignments/workflows/scaling/recycling/README.md)
to evaluate regressions. Reopen scheduling or storage decisions only against
a measured workload. The alternatives below record the design history.

**Implemented reader.** The grouped BGZF feeder (variant C in the input
experiment) is the only parallel input path. It feeds the shared compute
pool (design B in the original alternatives below). The separate fixed
field pool in the original design C remains an unimplemented alternative.
The pre-grouping implementation is preserved in commit `6fb850b3`.

```text
1 feeder                P−1 shared workers               1 caller
compressed bytes ──→ [inflate group + verify] ──→ ordered member cursor
                       ↑                                  │
                       └── [decode field range] ←── BAM lengths + bounds
                                    │                     │
                             decoded batches       views / encoded batches
```

| Choose | If the main requirement is | What changes | Main risk |
|---|---|---|---|
| [A · Parallel BGZF](#a-parallel-bgzf) | Speed up existing record-at-a-time code | Overlap inflation with the caller. Keep the BAM buffer and scalar decoder. | Serial field work limits full decoding. |
| [B · Shared workers](#b-shared-workers) | Handle scans, retention and full decoding with varying work per record | Add stable record storage, ordered batches and a shared pool for inflation and fields. | Queue contention and starvation under memory pressure. |
| [C · Dedicated stages](#c-dedicated-stages) | Sustain a known workload with explicit CPU placement | Use the same records and batches as B, assign fixed workers to each stage. | A change in content can leave workers idle. |

**[Public Mojo API review](#public-mojo-api)** · [Prototype results](#mojo-prototype-evidence)

**Implementation status.** The [consuming BAM traversal](../blazeseq/bam/batch.mojo)
runs inflation and full decoding through one [bounded pool](../blazeseq/io/_pool.mojo).
The caller frames records and can claim the next required job. Both batch
modes retain their data independently of the stream. Scalar traversal and
header startup use the same pool implementation with
an inflation-only queue. [Four-core workflow results](../benchmark/alignments/workflows/README.md)
cover both traversals. See the [benchmark report](../benchmark/alignments/suite/batches.md)
for whole-file and post-inflation comparisons.

[Current implementation and evidence](#starting-point) ·
[Capacity and progress](#d5-capacity) · [Errors and positions](#d6-ordering) ·
[Worker model](#d8-sizing) · [Verification](#how-to-evaluate-a-design)

## Scope and dependencies

The input is one forward pass over a BGZF-compressed BAM stream, from the
header to EOF or an early stop. No index, trusted record-start table,
filename classification, pilot scan or second pass is required. File,
memory and forward-only sources matter. Indexed queries, SAM line framing,
writing and parallel pileup are separate problems. Existing scalar readers,
including `BamReader(decoded=...)`, remain usable.

**Figure 1. Shared workers and storage lifetime.** Follow the numbered
stages. The bars show two alternative uses of a member, assuming no
other row pins it. Retaining either batch extends its storage lifetime beyond stage 6.

![Data flow and buffer lifetime for design B](figures/alignment-phase3.svg)

| Stage | Required input | Result | What can overlap |
|---|---|---|---|
| Source | Exclusive access to the next compressed bytes | Validated member envelope, compressed address, ordinal | Read ahead while capacity exists. One owner advances a stream. |
| Inflation | Complete member and exclusive decoder | Verified bytes or a failure for that member | Independent members can finish out of order. |
| BAM header | Verified byte prefix | Immutable dictionary plus first unread position | Inflate later members. No record job uses a partial dictionary. |
| Record framing | Next four length bytes and a known record start | One contiguous body or a bounded split-body allocation | Frame later rows while earlier rows undergo field processing. |
| Fields | Complete body, dictionary and requested representation | Bounds, scalar owner or pooled decoded fields | Different records or ranges can finish independently. |
| Delivery | Next record in stream order | Borrow, owner, EOF or first failure | Later completions can wait within the allowed memory. |
| Application | Delivered data | Filter, projection, pileup or retained results | Caller controls side effects and how long data remains live. |

Two independent facts constrain the design. A BGZF member can start
halfway through a BAM record. Its compressed address alone cannot establish
a record boundary. A complete record, however, can be checked or decoded
without the previous record once the header is available. The [SAM/BAM
specification](https://github.com/samtools/hts-specs/blob/master/SAMv1.tex#L909-L946)
defines the member and virtual-offset rules.

## Batch storage recycling

An encoded window owns three Mojo lists for payload, split bytes and
32-byte row descriptors. The final window release returns these lists
to a per-traversal cache. The caller swaps a recycled payload into
the BGZF reader when it takes the next whole member. Inflaters use
65,537-byte output buffers, including the decoder spare byte. A partial
first member still requires a copy. The same cache serves encoded
windows submitted to decoded field workers. Decoded output remains
independently owned.

The cache holds at most 16 free bundles. It discards payload capacity
above 256 KiB (the raw input read size), descriptor capacity above
2,048 rows and split capacity above 64 KiB. A miss allocates immediately.
The mutex protects the free list only. A worker can release the last
reference and a batch can outlive the stream. Closing the traversal
drops free buffers and disables further returns. Live batches stay valid.
The cache limits idle storage, leaving retained output under caller control.

[Workflows, allocation counts and retention trials](../benchmark/alignments/workflows/scaling/recycling/README.md)

## Grouped input measurements

On the i7-13700K, each process used the same four or eight physical cores,
including the feeder. Three interleaved full-file passes per cell used
warm ATAC, RNA and ONT BAMs. Each workflow verified its output against
a saved reference. Ratios below compare elapsed time, using the geometric
mean of six ratios of medians. Negative changes mean less time.

| Cores | Traversal | vs 6fb850b3 | vs HTSlib 1.25 | vs noodles-bam 0.101.0 |
|---:|---|---:|---:|---:|
| 4 | Views | −0.4% | −18.7% | −3.6% |
| 4 | Encoded batches | +2.6% | −15.8% | −0.1% |
| 8 | Views | −9.0% | −20.1% | −2.9% |
| 8 | Encoded batches | −18.5% | −17.5% | +0.3% |

The gains concentrate on short reads at eight cores. ONT HP1 and yield
both took slightly longer than the previous reader at eight cores.
Four-core batches regressed on all six tasks. Small differences are
uncertain with three trials. Decoded batches were tested separately for
correctness.

Eight-core MAPQ illustrates the cost. View time fell from 1.140 to
1.003 s. Voluntary context switches fell from 217,807 to 19,806 while
involuntary switches rose from 104 to 5,682. Peak RSS increased from
13.9 to 36.3 MiB. The median time to the first RNA view increased from
1.70 to 2.61 ms over five separate warm trials.

## Integrated benchmarks before the rolling BGZF change

[Measurements and reproduction](../benchmark/alignments/suite/batches.md) · [Trial data](../benchmark/alignments/suite/batches.csv)

At eight physical cores the batch path decoded whole BAM 5.16–7.11×
as fast as the same batch path on one core. One-core scalar decoding
was faster on every file. For HiFi and RNA the four-core post-inflation
medians were already lower than the eight-core medians.

![Full decode speedup](../benchmark/alignments/suite/batch-scaling.svg)

## Reader implementation

### Scalar path and header startup

```text
_feed                      acquire capacity and frame compressed groups
  _Group.run               inflate all members up to the first error
  BgzfReader._advance      wait once per group, swap out one member at a time
  read_into                copy verified bytes into BamReader._buffer

BamReader._next_body       read little-endian size, ensure body, take span
  _BamBounds.scan          bound the four physical fields through QUAL
  next_view                borrow body + dictionary
  read_into(record)        copy encoded body and referenced names
  read_into(decoded)       check full layout, then fill reusable owned fields
```

The [BGZF reader](../blazeseq/io/bgzf.mojo) reads inline with one worker,
a nonseekable file or a custom source. Otherwise the feeder is the sole
owner of compressed reads. It publishes at most `2 × (P−1)` groups, each
with at most 128 KiB compressed and 64 members. The member cap limits
expansion on highly compressible input. A group owns a decoder and
reusable output lists. Its verified prefix precedes any framing or CRC
failure. The caller releases its slot only after consuming that prefix.
If all slots are occupied, the feeder sleeps until retirement or stop.

The compressed cursor can lead the virtual offset. Only publication of
each verified member advances the logical address. Consuming traversal
takes the reader, including its cursor, buffered suffix and active pool.
It transfers remaining member buffers into stable windows. The feeder
can then reuse the slot without waiting for user batches to be dropped.

The [BAM reader](../blazeseq/bam/reader.mojo) owns a
[BufferedReader](../blazeseq/io/buffered.mojo) and header. Its current
`tell()` works because unread decoded bytes come from at most one member.
Bypassing the buffer changes both the lifetime of a view and the calculation
of the next position.

| Reference implementation | Parallel unit and handoff | BAM work |
|---|---|---|
| [HTSlib 1.25](https://github.com/samtools/htslib/blob/1.25/bgzf.c#L1618-L1709) | BGZF reader thread dispatches decode jobs to a pool. The reader [takes ordered results](https://github.com/samtools/htslib/blob/1.25/bgzf.c#L1028-L1064). | [bam_read1](https://github.com/samtools/htslib/blob/1.25/sam.c#L808-L884) consumes the stream into a reusable `bam1_t`. |
| [noodles-bgzf 0.55](https://docs.rs/noodles-bgzf/0.55.0/src/noodles_bgzf/io/multithreaded_reader.rs.html) | A reader submits numbered batches to a pool. Bounded completion and recycle channels feed an ordered receiver. | [noodles-bam 0.101](https://docs.rs/noodles-bam/0.101.0/src/noodles_bam/io/reader.rs.html) offers `read_record` and `read_record_buf` on the ordered stream. |

Both inform A. B and C add an independent scheduling boundary after BAM
framing. A reusable BGZF pool alone cannot provide parallel materialization.

### What the measurements establish

[Phase 2, one P-core, warm files](../benchmark/alignments/suite/compact-layout.md).
BlazeSeq medians in milliseconds over five trials. Pre-inflated timing
still includes buffered reads, the header and framing.

| Input | Records | Pre-inflated scan | Whole scan | Pre-inflated full decode | Whole full decode |
|---|---:|---:|---:|---:|---:|
| HG00096 chr11 | 6,412,020 | 213.91 | 1,814.46 | 1,223.39 | 2,802.84 |
| HiFi prefix | 26,297 | 46.64 | 626.98 | 111.04 | 701.27 |
| Long RNA | 554,208 | 70.71 | 380.14 | 281.87 | 597.34 |
| ONT 5mC | 161,955 | 18.85 | 113.60 | 90.77 | 185.32 |

Full decode took 5.72× the pre-inflated scan time on chr11 and 2.38×
on HiFi. That makes a single fixed split questionable. Subtracting these
columns would mix input sizes, buffering and decompression. Use direct
stage measurements to choose workers.

**Correctness baseline.** With one and four BGZF workers the five existing
read paths emitted identical ordered logical dumps on 22,207 sampled BAM
records across these inputs. The 148 split/error cases covered 37 cuts,
two worker counts and a valid or invalid second row followed by a corrupt
member. These were scalar baseline tests. Batch tests exercise cancellation, splits,
retention and failures in concurrent work. Scheduling order can vary.

**Earlier experiments.** The following results used independent C++20
probes with libdeflate, HTSlib helpers and different field storage. Their
timed intervals and input sets differ from the Mojo runs above. They guide
the alternatives. They provide no estimate of Mojo speedup.

| Study | Observation | Design consequence |
|---|---|---|
| M1d, M2 · framing | Six inflaters and one ordered framer reached 5.96× median counting speedup on eight inputs. Alternative boundary encodings differed by about 1% in aggregate on the controlled repeat. | Start with one cursor and simple per-record ranges. Revisit if measurements show framing saturates. |
| M1e · split rows | A MAS-Seq record crossed 1,278 members. Separate body storage peaked at 79.7 MiB despite 2 MiB nominal slot capacity. | A slot limit alone cannot bound memory. |
| M1f · retention | Under 8 MiB with bursty total RNA consumption, 8 borrowed slots took 218.76 ms, copying took 161.31 ms, 18 borrowed slots took 142.59 ms. | Charge input and retained output separately. Compare equal byte budgets. |
| M1h–M3 · worker choice | On 48 additional decisions the rule mixing shared and inline work cost 4.04% above the sum of best tested medians, always sharing 5.57%, a trained dedicated split 18.14%. The rule's worst loss was 38%. | Keep both sharing and inline work possible. Test a dedicated split against the same operations. |
| M4 · placement | Xeon 14→28 cores improved 6/9 shared inline cases. EPYC 24→48 improved 0/9. | Include the caller and any input thread in the budget. Test one socket before crossing it. |

## Decision table

Each row identifies a choice that can be changed independently subject to
the constraints below. The detailed sections follow the data from source
to caller.

| Decision | A · Parallel BGZF | B · Shared workers | C · Dedicated stages |
|---|---|---|---|
| [D1 · Request](#d1-request) | Any scalar call | Scalar or typed batches | Scalar or typed batches |
| [D2 · Input](#d2-input) | Caller admits members | Framer admits members | Framer or counted I/O lane |
| [D3 · Framing](#d3-framing) | Existing contiguous buffer | Member spans plus split storage | Same as B |
| [D4 · Lifetime](#d4-lifetime) | Current row or owner | Block-backed encoded or pooled decoded | Same as B |
| [D5 · Capacity](#d5-capacity) | Bounded members, scalar limits | Shared byte budget with progress reserve | Partitioned quotas with progress reserve |
| [D6 · Ordering](#d6-ordering) | Resequence members | Resequence members and ranges | Same as B |
| [D7 · Execution](#d7-execution) | Inflate only | One pool, two job kinds | Fixed pools, optionally separate delivery |
| [D8 · Sizing](#d8-sizing) | Member window | Bounded dynamic assignment | Model-ranked static split |

**Constraints on combinations.** Changing the worker policy preserves
the range format and release rules. Scheduling fields ahead requires a
known representation or work common to all representations. Direct views
require stable storage, even with dedicated workers. A separate caller
or input thread consumes part of the same CPU budget.

A compact review can name one design and list only deviations. For
example, **B with D2 dedicated input and D5 partitioned quotas** keeps the
shared pool and both batch forms. It spends one fewer core on the pool
and gives each kind of storage a fixed minimum. The relevant tests become
blocked input, delayed consumers and imbalance between the quotas.

## D1. Request

**What can a worker do before the caller asks for a record?** A caller
can mix all three operations in one pass. A malformed tag in a row used
only for a flag test must remain unobserved. Always decoding ahead would
change program behavior.

| Request | Work permitted before delivery | Data seen by the caller |
|---|---|---|
| `next_view()` | Frame and run `_BamBounds.scan` | `AlignmentView` borrowing body and dictionary |
| `read_into(record)`, `next_record()` | Same bounds. Copy the body and required reference names. | Independent `AlignmentRecord[BAM]` |
| `read_into(decoded)`, `next_decoded()` | Bounds, `_checked_layout()`, then `_store_checked` | Independent `DecodedAlignment` with typed tags |
| `validate()`, field access, cursors | Only when requested on the returned value | Same field checks and errors as [today](../benchmark/alignments/suite/deferred-validation.md) |

**Mixed scalar reads, all designs.** Retain the current calls and
`workers=` meaning. Speculation ends at common framing and bounds.
Choose the owner operation on demand. A caller switching from a view to
decoded output does not flush a speculative queue of decoded rows.
Existing `records()`, `decoded_records()` and `views()` retain their
diagnostic behavior. Pileup keeps its coordinate sweep and owns active
records as [today](../blazeseq/alignment/pileup.mojo).

### Public Mojo API

**Sequential BAM.** Scalar and batch paths coexist. Each example assumes
a function that `raises` and starts a separate pass unless it explicitly
resumes a stream.

#### Open and inspect the reader

```mojo
from blazeseq import Alignment, BamReader, DecodedAlignment

var reader = BamReader(path, workers=8)
print(reader.header().reference_count())
```

| Existing entry point | Contract |
|---|---|
| `BamReader(path, ...)` or `BamReader(source^, ...)` | Path or compressed byte source. Read the header before returning. Options are `capacity`, `max_capacity`, `max_header_bytes`, `backend=.auto` and `workers=1`. |
| `BamReader(decoded=source^, ...)` | Already inflated bytes. Same three capacity limits. Set `workers` for parallel decoded batches. Skip BGZF work. |
| `header()`, `has_more()` | Borrow the header. Check for possible input. Only a checked read establishes clean EOF. |
| `backend()`, `workers()`, `missing_eof_marker()` | Available for BGZF sources. Check the marker after clean exhaustion. |
| `tell()`, `seek(position)` | Conditional on source capabilities. Positions are virtual offsets at record boundaries. |

`workers=P` accepts 1–64. The compute budget includes the caller.
Parallel BGZF uses one additional feeder, so `workers=4` uses five
pipeline threads. The caller handles BAM framing and may help with field
jobs. One worker runs inline. Already inflated bytes need no feeder and
only decoded batches use a pool.

#### Read one row at a time

**Multithreading does not require public batches.** Each scalar request
chooses its own representation. Workers may prepare common framing and
bounds. The caller copies or fully decodes the requested row.

| Checked call | Ordinary loop | Result | Can survive reader advancement? |
|---|---|---|---|
| `reader.next_view()` | `reader.views()` | `AlignmentView` | No. Use `row.to_record()` to retain it. |
| `reader.next_record()` | `reader.records()` | `AlignmentRecord[BAM]` | Yes, encoded owner with referenced names. |
| `reader.next_decoded()` | `reader.decoded_records()` | `DecodedAlignment` | Yes, independently owned decoded fields. |
| `reader.read_into(record)` | `while reader.read_into(record)` | Reuse an encoded owner | Contents survive until successful replacement. |
| `reader.read_into(decoded)` | `while reader.read_into(decoded)` | Reuse a decoded owner | Same replacement rule with full validation. |

```mojo
var reader = BamReader(path, workers=8)
for row in reader.views():
    if row.flags().is_unmapped():
        break

# The next call reads the next alignment, even inside a prepared range.
var decoded = DecodedAlignment()
while reader.read_into(decoded):
    print(decoded.qname(), decoded.sequence_length())
```

All `next_*` calls return `Optional` and raise `ParseError`. Both
`read_into` overloads return `False` at EOF and preserve the previous
destination on EOF or error. Ordinary loops report a diagnostic and stop
on error. Accessors can still raise when inspecting deferred encoded fields.
A malformed tag in a later row must never terminate a flags-only scan.

#### Select batches at compile time

| Call | Reader ownership | Loop yields | Row inside batch |
|---|---|---|---|
| `reader^.batches()` | Take the reader | `AlignmentBatch` | `AlignmentView` |
| `reader^.batches[decoded=True]()` | Take the reader | `DecodedBatch` | `DecodedAlignmentView` |
| `BamReader(path, workers=8).batches[decoded=True]()` | Take a temporary | `DecodedBatch` | `DecodedAlignmentView` |

`batches[decoded: Bool = False](*, max_records: Int = 4096)` consumes
the receiver exactly once. Omit the selector for encoded output.
The initial 4,096 limit is a provisional ceiling, measured in records.
An encoded batch ends at a window boundary or the cap. A decoded batch
can join adjacent ready ranges up to the cap. Either can be short.

**Encoded batches.** Filter directly on stable bytes. Copy only selected rows.

```mojo
var reader = BamReader(path, workers=8)
var kept = List[reader.Record]()
for batch in reader^.batches(max_records=1024):
    for row in batch:
        if not row.flags().is_unmapped():
            kept.append(row.to_record())

# AlignmentRecord is movable. Borrow elements by index.
for i in range(len(kept)):
    print(kept[i].flags().is_unmapped())
```

Keep the entire batch by moving it. Its input allocation and dictionary
remain live across advances and after the consuming stream is dropped.
Use a named stream to resume after a break. The original reader is moved.

**Decoded batches.** The traversal owns the input. Workers can decode ahead.
A loop over a named traversal borrows it. A delivered batch owns its
field buffers. Its rows borrow those buffers.

```mojo
var reader = BamReader(path, workers=8)
var stream = reader^.batches[decoded=True]()

for batch in stream:
    for row in batch:
        print(row.qname(), row.sequence_length())
    break

# Resume the same traversal. The original reader was moved.
for batch in stream:
    print(len(batch))
```

Omitting `^` on a named reader produced the compiler
note “consider transferring the value with '^'”. For a single pass, a
temporary avoids a named reader and transfer sigil.

```mojo
for batch in BamReader(path, workers=8).batches[decoded=True]():
    for row in batch:
        print(row.reference_span())
```

**Checked iteration and retention.** Use `next_batch()` to distinguish
EOF from failure. Move either kind of batch to keep it. No explicit
release call or public buffer recycler is required.

```mojo
var stream = BamReader(path, workers=8).batches[decoded=True]()
if case .some(var first) = stream.next_batch():
    var saved = first^
    _ = stream.next_batch()
    for row in saved:
        print(row.qname())
```

| Surface | Semantics |
|---|---|
| `stream.next_batch()` | `Optional[Batch]`, raising `ParseError`. Deliver a valid prefix first, then report a deferred error on the next pull. |
| `for batch in stream` | File order. Diagnose an error and stop. No per-element result wrapper. |
| `len(batch)`, `for row in batch` | Count and visit logical rows in input order across completed ranges. |
| `batch[i]` | Checked zero-based borrow. O(1) encoded, O(log groups) decoded. Iteration advances in O(1). |
| `stream.header()`, `stream.missing_eof_marker()` | Forwarding on the consuming traversal, with the same source restrictions. |
| `max_records` | Optional positive cap for either call. The byte limit, available input and EOF can shorten a batch. |

Provide dedicated iterators over the stream and batch. On this toolchain
ordinary iteration of `List[reader.Record]` requires `Copyable` and fails
for movable encoded owners. The scalar smoke test used indexed borrows
for retained records and resumed with `read_into(decoded)` after a break.

The schedule, range count and inflator grouping stay private. A batch
`read_into` overload and a public byte-budget keyword are deferred.
The consuming stream has no scalar fallback, seeking, indexed queries
or pileup. A caller that needs those operations keeps the reader.

#### What break consumes

| Action | Next usable position |
|---|---|
| Break a scalar loop after row 100 | Reader resumes at row 101 in any scalar representation. |
| Break only the inner row loop | The whole batch was delivered. The outer loop advances normally. |
| Break either batch loop after a batch ending at 1024 | Resume the named stream at 1025. |
| Drop the consuming stream or break a temporary traversal | Release stream resources. Retained batches survive. There is no reader to rewind. |

#### Write downstream code once

```mojo
def mapped[A: Alignment](ref row: A) -> Bool:
    return not row.flags().is_unmapped()
```

| | Borrowed | Independently owned |
|---|---|---|
| Encoded | `AlignmentView` | `AlignmentRecord[BAM]` |
| Decoded | `DecodedAlignmentView` | `DecodedAlignment` |

Use `Alignment` for names, reference and mate IDs, coordinates, flags,
mapping quality, template length, sequence, quality, CIGAR, tags, base
modifications and projections. Existing field-specific errors still apply.
Use `DecodedAlignment(row)` or `decoded.replace(row)` for an encoded
view or a decoded batch row. A decoded batch row has no `replace`.
The copy rebases text and typed array offsets and needs no source bytes.

**Existing adjacent APIs.** Indexed readers retain `query(index, region)`,
`query(index, name, start, end)`, `query_many(index, regions)`,
`query_unmapped(index, include_placed=False)` and `execute(plan)`. Their
cursors keep the scalar API. `reader^.pileup()` and `hits^.pileup()`
still consume their sources. No new SAM, indexed, writer or Python API
is proposed here.

#### Execution and storage

1. Transfer the reader and drain unread header or scalar bytes.
2. Continue the same ordered member cursor. Pool workers verify CRC,
   trailer size and payload consumption. Already inflated sources use
   256 KiB reads after the initial buffer.
3. Move verified output into a stable window. Assemble a split record
   incrementally. Walk lengths and scan required bounds on the caller.
4. For encoded traversal, return a slice of this window. For decoded
   traversal, reserve output space by estimated bytes and dispatch ranges.
   Each writer owns its own decoded pool. Release its input on completion.
5. The caller drains a ready prefix, moving whole field groups into the
   delivered batch. If the oldest required job is unclaimed, the caller
   can execute it. A named stream keeps work across a loop break.

`DecodedAlignmentView` implements the shared scalar trait directly with
pooled field accessors. The storage-generic wrapper remains a prototype.
The compiler checks row and tag-array origins against the batch.
The retained owner supports both construction and `replace` from a row.

**Implementation check.** An out-of-tree differential run used
600,636 records from total RNA, chr11, HiFi, ONT chromatin, ONT
modifications and RNA prefixes. The scalar decoded reader used one
worker. Encoded batches used two workers and a 71-row cap. Decoded
batches used four workers and a 97-row cap. Query names and flags
matched for encoded rows. Query names, both reference names, sequence,
quality, CIGAR and tag counts matched for decoded rows. This run checked
correctness only. The batch tests also cover typed payloads, retention,
invalid lengths and fields and long CIGARs.

### Mojo prototype evidence

**Out of tree, separate experiments.** The consuming overload, named
resumption, temporary iteration, retained output, missing transfer diagnostic,
short batches and delayed error were exercised with a synchronous lookahead
probe. The compile-time selector chose different batch types. The encoded
borrow overload in the consuming probe was a signature stand-in.

The decoded storage and concurrency tests used 600,636 records from six
real BAM prefixes of approximately 64 MiB each, after inflation and framing.
Four physical cores, 12 ranges per batch, two sets of slots, nine timed
trials per policy. The table shows median changes in elapsed time across
the six inputs against all four cores decoding on demand. Negative means
faster. Each range targeted 256 KiB of record bodies.

| Consumer | Output | 3 decoders + dedicated consumer | 3 decoders + caller helping |
|---|---|---:|---:|
| Base and quality histograms | Reused owners | −26.3% | −27.1% |
| Base and quality histograms | Fresh field pools | −25.5% | −28.9% |
| MAPQ and flag histograms | Reused owners | +20.1% | −7.0% |
| MAPQ and flag histograms | Fresh field pools | +21.3% | −5.0% |

Helping reduced median time in 23 of 24 comparisons. Light consumption
on total RNA with fresh pools took 3.5% longer. The probes measured
decode and ordered consumption. See the [integrated results](../benchmark/alignments/suite/batches.md) for whole BAM.

## D2. Input

**Reference path.** One task owns the compressed `Reader`. Read the next
BGZF envelope using `_frame` rules, including extra subfields, member
size and ISIZE. Assign an ordinal and compressed start before dispatch.
Give a job immutable compressed bytes, exclusive output space and exclusive
access to a decoder. Reuse [_Decoder](../blazeseq/io/bgzf_backend.mojo)
with the existing libdeflate preference and zlib fallback. Verify each
member before exposing bytes. Return compressed storage at decode completion.

For B and C, parse the BAM header once over the ordered member stream.
Reuse the header parser behind a byte cursor. Keep the final member's
unread suffix and exact byte position. Freeze header storage and dictionary
locations until every worker has joined and the last encoded user releases the dictionary.
A retains the current header path.

| Alternative | Copies and concurrency | When it is useful |
|---|---|---|
| Caller or framer reads, one copy into each stable input slot | Simple source ownership. Blocking I/O occupies this lane. | First candidate for regular warm files. |
| Dedicated source owner | Overlap reads with framing. Costs one of the available execution lanes. | Blocking reads demonstrably delay the next required member. |
| Borrow slices from immutable compressed chunks | Avoid most member copies. Split members need assembly and a chunk can be pinned by its last job. | Only if compressed copying is a measured bottleneck. |

For a potentially blocking source, avoid a speculative blocking read on
the delivery lane when earlier output could be returned. Admit on demand
or use an independently stoppable source owner. Generic
[`Reader.read_into`](../blazeseq/io/readers.mojo) provides no cancellation
operation. Keep arbitrary blocking readers on demand unless the source
has an explicit interruption contract. No background task may outlive it.

**Sizing.** One internal group is one inflate job. Neither its compressed
byte limit nor its member limit fixes the public batch size. A public
batch has a row limit and borrows or owns its own storage.

## D3. Framing

A keeps [`_next_body`](../blazeseq/bam/reader.mojo). B and C walk verified
members in ordinal order. Publish a descriptor only when its whole body
is available. A descriptor contains offsets into stable storage.

| Object | Implementation |
|---|---|
| Member | Ring position, compressed offset, verified length, owned input and output buffers, error. |
| Record | Logical byte start, signed start and end, `_BamBounds`. A negative start selects split storage. |
| Range | First row number, immutable input slice, byte estimate, exclusive output and optional ordered failure. |

**Framing procedure**

1. Save the logical position before the length word. Gather
   up to four bytes across verified members. Empty members produce no bytes.
   EOF with zero pending bytes is clean. EOF partway through a word or body
   is truncation.
2. Decode little-endian `block_size`. Reject values outside
   `[32, 2³¹ − 1]`, then apply `max_capacity` to the body alone. Keep the
   current error precedence and checked arithmetic.
3. If the entire frame is contiguous, reference its member directly. For a
   split length or body, append verified fragments to one
   charged growable buffer. Release each consumed input reference as soon
   as possible. Never reserve a full body from an untrusted length alone.
4. Emit one complete row in order. Flush a partial range on a row or byte
   limit, pressure, EOF or failure. Never wait for a full range to free an
   input slot needed by the next record.

**Figure 2. Split length, split body and a valid prefix.** Each member has
its own CRC. Suppose the worker for M13 finishes first.

```text
M10  [header tail][row 7][2 bytes of length 8]
M11  [2 bytes of length 8][body 8 ............]
M12  [empty]
M13  [..... body 8][row 9][row 10]      M14  [CRC failure]

row 7    references M10                     can publish before M13
row 8    assembled from M11 and M13          starts in M10
row 9    references M13                     may finish before row 8
row 10   references M13                     also holds M13 live
```

A failed refill while assembling row 8 belongs to row 8. If M13
itself fails verification none of its bytes are usable. With M13 valid,
a malformed tag in row 9 stops decoded output after row 8. A bounds-only
scan can instead reach the M14 failure after row 10.

**Alternative.** Store runs and repeat the length walk in field workers,
or pack adjacent members into one allocation. M2 reduced carry copies on
fragmented ONT from 108.4 to 33.0 MB with packing, while shared decoded
time moved from 61.66 to 61.50 ms. Use dense descriptors first. Speculative
record-start detection would need independent proof against false starts.

## D4. Lifetime

**One input representation.** A stable window owns the verified member
and at most one assembled record that started earlier. The shared
dictionary and member are held at window granularity. Construct an
`AlignmentView` on request. The 32-byte descriptor holds an `Int64`
logical position, two `Int32` offsets and 16 bytes of `_BamBounds`.
The consuming stream has no public virtual-position API.

| Output | Storage held by the application | Last use of input |
|---|---|---|
| Scalar view | Borrow of current body and dictionary | End of borrow |
| Scalar owner | Independent encoded or decoded row | Successful copy or decode |
| Encoded batch | Descriptors, referenced buffers and dictionary access | Last dependent batch or job releases them |
| Decoded batch | Ordered groups of decoded fields, independent of input and reader | Last dependent decode finishes |

**Encoded retention.** Pin the immutable window and dictionary through
batch-level handles. The application can hold the first batch and still
pull the next. Releasing a retained batch requires no reader and no
further pull. No per-row reference counting or separate detached batch
format is needed. Use `row.to_record()` for selective ownership.

**Decoded storage.** Give each output range one writer with exclusive
capacity. Apply the same full checks and field conversions as scalar
[DecodedAlignment](../blazeseq/alignment/decoded.mojo). Publish completed
ranges in file order by moving their owners into `DecodedBatch`. No worker
appends to another worker's lists. Release input dependencies after decoding,
even when the caller retains output. A batch needs no reader to be destroyed.

- The measured pooled layout uses 88 bytes of metadata per row, including
  `_Core`, `_CigarStats` and eight `UInt32` boundaries for query name end,
  reference end, mate name start, names end, bases end, qualities end,
  operations end and tags end. Previous ends delimit consecutive rows.
  Bound each pool before narrowing. Keep oversize handling explicit.
- Each range owns names, bases, qualities, operations and a single
  [typed tag store](../blazeseq/alignment/decoded_tags.mojo) with entries,
  text and seven typed lists. Rebase value offsets to the range and restrict
  lookup and iteration to the row's entries. Preserve long-CIGAR `CG`
  handling. Test neighboring rows with identical tags and different arrays.
- `DecodedAlignment` remains independent. `DecodedAlignmentView[o]`
  contains a pointer and a row index. Its origin comes from an immutable
  group in the batch. Mutation and replacement belong to the owner.

**Lifetime tests.** A mutable pool reset compiled with a live row and
triggered an assertion on later access. The revised interior borrow rejected
replacement and clearing of the range list while a row remained live, and
rejected `replace` on a borrowed row. Require these negative tests on the
real iterators, including escaping a nested tag or array after batch drop.

**Evidence for a separate decoded representation.** The current decoded
owner has 13 lists and 416 inline bytes. Six reusable slots on the ONT
chromatin prefix held 35.84 MiB of owner capacity versus 6.80 MiB pooled
after a pass. These are storage capacities, not process RSS. Fresh pools
also performed well in the [concurrency probe](#mojo-prototype-evidence).
The decoded field pools are independent of input recycling. The wrapper and direct access probes
produced identical optimized x86-64 loops after label normalization.
Across six prefixes, 12 trials of ten scans each, elapsed differences
ranged from −0.84% to +2.00%, excluding decoding. Verify again with the
complete `Alignment` surface.

## D5. Capacity

**Implemented soft limit.** The scheduler bounds input and field slots
separately. Parallel input uses `2 × (P−1)` groups. Decoded ranges have
one slot inline or `2 × P` slots in parallel. A decoded range reserves the sum of `128 + 8 × body_bytes +
resolved_name_bytes` per row. The factor budgets for small typed tags
expanding into entries. The caller stops admitting ranges at 64 MiB of
estimated in-flight field work. An oversized row runs alone and still
obeys the reader's body limit. A pending split grows only as bytes arrive.

This estimate does not cap process RSS. It excludes allocator slack,
the header, compressed member slots, split storage, thread stacks and
user-retained output. Measured peak RSS is in the trial CSV. The stricter
accounting rules below are design constraints for a future hard cap.

**Capacity example.** At four workers the six input groups can contain
768 KiB compressed and up to 24 MiB of inflated payload, excluding
spare bytes, buffers transferred out, allocator capacity and decoder state.
Actual sizes depend on member counts and ISIZE. A batch of
4,096 decoded owners requires 1,703,936 inline bytes. For the same count
the pooled metadata uses 360,448 bytes and encoded descriptors
use 131,072 bytes. These exclude payloads, pinned members and range
overhead. A record-count limit alone misses the dominant cost on tag-heavy rows.

**Progress rules for a hard cap**

1. Before dispatch, reserve the completion entry and the capacity to start
   the job. A finished job writes its own entry. It never waits for space
   in a second queue behind a later job.
2. Keep a minimum path for the earliest unresolved row — a readable member,
   split-body progress, a descriptor and an output position. Later work
   cannot consume that reserve. Seal partially filled batches before waiting.
   Admit owned output capacity in stream order. If actual sizes are unknown,
   hold later bodies as input until sizing completes or serialize the
   uncertain allocation. Do not let a younger owner permanently trap bytes
   needed by the first incomplete row.
3. If a range or owner needs more capacity, account for every growing list, including
   tag arrays. Use a checked sizing pass or a budget-aware builder. A worker
   unable to grow yields the row and its reservation request. It cannot
   block the only worker able to finish earlier work. Prioritize earlier
   requests. Reclaim a younger result only if its source bytes remain
   available for retry. Never discard the only copy on a forward stream.
4. For a row larger than the normal target, drain the deliverable prefix,
   stop younger admissions and handle it alone. Grow incrementally. A row
   within the format and reader limits that cannot fit even alone under an
   explicitly hard budget gets a distinct resource error at that row.
   A larger target batch size must never be required for correctness.
5. Release a batch without requiring a second read. No internal
   lock is held while yielding data or calling application code.

**Alternatives.** A soft cap can permit one separately charged oversized
row up to the reader limit. It must report the overrun and cannot promise
a hard cap. A strict budget requires controlling allocation capacities in
the current list-based owners. Until that is demonstrated, restrict the
guarantee to the storage actually controlled. The existing scalar reader's
[default body limit](../blazeseq/CONSTS.mojo) is 1 GiB. Silently applying
a smaller bulk budget to scalar calls would reject previously valid input.

## D6. Ordering

Publication has two independent orderings. Inflation groups can complete
out of order. The framer consumes only the next verified member. Field jobs
complete by range ordinal. The caller receives only the next contiguous
sequence of rows. A failed range carries its valid prefix and the earliest
local error. Never choose the first worker to report an error.

```text
time →            t0             t1             t2              t3
range 20         running ────────────────────→ rows 80..83
range 21         running ─────→ row 84, error at 85
range 22         done 88..91
caller           waits          waits          gets 80..84     raises at 85
```

| Event | Required behavior |
|---|---|
| Header failure | Fail open before exposing records. Discard later work. |
| Bad member, partial length or partial body | Preserve earlier complete records. Attribute the failure to the next required row. Include the compressed member address for BGZF failures. |
| Earlier record fails after a later error is known | Stop submitting beyond the known failure. Finish earlier work and publish the earliest observable failure. |
| Invalid quality, CIGAR or tag seen only by an accessor | Preserve the existing accessor's error and validation timing. A view access error does not poison the reader. |
| EOF | Drain valid results, then return clean EOF. Report a missing terminal marker only after physical exhaustion. Skip interior empty members. |
| Parse failure | Explicit advancement raises once at the failing row, retaining the last successful owner. Subsequent reads report the existing failed state. Convenience iterators diagnose and stop. |
| Destruction of reader or consuming stream | Stop admission, wake waiters, cancel unstarted jobs, finish or join live jobs and release their storage. No speculative error after the requested prefix is emitted. |
| Breaking a loop over a live reader or named stream | Preserve unread data and the next position. A delivered batch advances the cursor by its entire length. |

**Positions.** Keep separate cursors for bytes read ahead, bytes framed
and rows delivered. `tell()` observes the next committed row boundary.
Track each member's compressed base and within-member offset. At an exact
end use the next compressed address and zero, including after 65,536
bytes. Keep the logical stream offset for `ParseError.file_position`
separate from `VirtualOffset`. Never add a length to a packed virtual
offset. Track both the start of a split length and the position after
the last delivered body.

**Seek and restart.** Stop admission, wake the feeder, join it and close
the worker pool before repositioning the source. Reset the ring cursor
and resolve a nonzero within-member offset inline. The next refill restarts
the workers with the same queue storage. Shutdown clears all borrowed
job references after joining the threads. Consuming batches remain
forward-only.

```text
group   free → filling → inflating → verified prefix → retired → free
range   free → reserved → processing → ready → delivered → free
failure                    worker error → ordered failure → release
```

**Synchronization.** A slot has one writer at a time. Publish data
and status together under a lock or by a release store paired with an
acquire load. Reuse requires all readers to finish. A generation detects
stale completion but cannot protect freed memory. Pin the backing
allocation across reader moves, keep decoder state exclusive, join before
freeing the header and wake both producer and consumer waits on stop.
Keep waits predicate-based. Compare blocking against bounded spin then
park. Charge spinning to CPU time.

**Alternative to the completion window.** Join a bounded wave, inspect
its results in order and publish the valid prefix. This simplifies
lifetime proofs at the cost of waiting for the slowest job in each wave.
The rolling alternative lets a ready prefix advance immediately.

## D7. Execution

**B uses one bounded pool.** Workers claim either BGZF inflation with CRC
verification or complete record ranges. A decoded traversal
authorizes full validation and pooled output ahead of demand. Scalar
reads and encoded batches authorize only common framing and bounds ahead.
A caller waiting for the next decoded batch may claim an unstarted range
for that batch using the same exclusive reservation protocol. Deliver a
ready prefix first. Admit bounded later work so workers can decode during
application processing. No dedicated consumer is required.

The batch setting counts the caller once, whether it frames, waits,
helps or processes a result. Benchmark affinity limits the whole process,
including runtime and peer-library threads. Forward-only
sources admit input on demand. A file handle can refer to a pipe. Both
compressed and already inflated input check seekability before reading
ahead, so the first complete batch can return while the writer is open.
Seekable BGZF files and memory use a feeder.

| Runnable work | A | B | C |
|---|---|---|---|
| Admit compressed members | Caller | Dedicated feeder | Ordered framer or one source owner |
| Inflate and verify | Inflaters | Shared pool | Inflaters |
| Walk lengths and assemble fragments | Caller | Ordered framer | Ordered framer |
| Scan bounds or decode ranges | Caller | Shared pool and waiting caller | Inline or field workers |
| Publish and consume in order | Caller | Caller also frames, unless separated | Caller also frames, unless separated |

**Caller as framer.** On each pull, return a ready prefix first. Otherwise
retire completions and release references, advance the next verified
member, issue eligible work and only then wait for a state change. Never
block solely on free input space when consuming a ready result can free
that space. When the application is holding a batch, workers can finish
admitted jobs. Only a separate framer can advance new ranges during that
pause.

**B scheduling.** Two bounded FIFO queues alternate when both have
work. The waiting caller checks the head of the field queue before
parking. The pool mutex guards claim, completion and shutdown, with one
condition for new work and one shared by the caller and feeder. Workers never wait
for another worker. Range results stay in their reserved slots until
ordered delivery. Terminal errors and destruction cancel queued work,
wake sleepers and join active workers before freeing the pool.

**C scheduling proposal.** Give inflation and fields independent worker
quotas. Bound queued work and output reservations for each lane. Keep
one ordered framer. If the caller consumes slowly, test a separate framer
so the caller can consume concurrently. Charge that lane against `P`.
A bounded queue absorbs bursts, never sustained excess demand.

**Runtime boundary.** The POSIX worker pool stores a typed callback
and an untracked address for each submitted job. Input groups and field
slots live in fixed allocations that survive reader moves. The consuming
traversal joins workers before freeing its field slots. The reader joins
the feeder and workers before freeing the source or groups. Linux x86-64
is tested. The Darwin ABI path requires independent verification.

## D8. Sizing

**Use the model to shortlist dedicated experiments.** Normalize sampled
work to the same records or input interval even when job sizes differ.
Let `I`, `F`, `V` and `S` be measured service time per interval for
inflation, ordered framing, requested field work and ordered consumption.
Let `R` be source CPU service and `Aᵢ` the time compressed interval
`i` actually becomes available. Do not count blocking I/O as CPU service.

```text
p = inflation workers       w = field workers       p ≥ 1, w ≥ 0
r = separate source owner   c = separate consumer   r,c in {0,1}
P = 1 + p + w + r + c       one ordered framer, P > 1

ordered = F + [r=0] R + [w=0] V + [c=0] S
Hfixed  = max(ordered, I/p, V/w if w>0, R if r=1, S if c=1)
Hpool   ≥ max(ordered, (I + Vpool)/k, R if r=1, S if c=1)
```

The shared bound uses `k = P − 1 − r − c` shared workers. For this
line use `ordered = F + [r=0] R + Vinline + [c=0] S` and
`Vinline + Vpool = V`. Brackets equal one when true. The original
resident model sets `R = 0`. The source term and shared bound above are
design extensions. The pool must be measured directly.

**Worked example, illustrative service times.** At eight cores with
`I=60, F=6, V=30, S=4` µs per interval and resident input, A uses seven
inflaters but is limited by 40 µs of serial work. C with five inflaters
and two field workers scores `max(10,12,15)=15` µs. Four plus three
also scores 15 µs. B with seven shared workers has an optimistic lower
bound of `max(10,90/7)=12.86` µs. Queue and memory costs can reverse
that ranking. If `V=1`, A scores 11 µs and B's bound is 10 µs. Much
less time is available to pay for handing off fields.

To rank splits, enumerate legal integers at the same `P`. Score both
consumer placements. Keep two distinct low-cost splits, the inline
control and the shared candidate. A sustained rate must also fit the
source rate, slot reuse and byte budget. For `q` equivalent slots with
mean holding time `L`, throughput cannot exceed `q/L`. An inflation job cannot
begin before `max(Aᵢ, slot available, worker available)`. When ordering
or bursts dominate, replay measured completions and releases instead
of ranking by means alone.

**No mandatory prefix.** In the retrospective M1h static grid the two
model choices included the fastest measured split in 40/40 decisions.
Charging a serial pilot raised the summed time from 4.086 to 4.723 s,
above 4.479 s for reusing empirical choices. Refit on Mojo. Measure
shared scheduling directly and only consider online adaptation using
work the application already requested. Test first-touch placement and
one socket before adding another. Measure cache traffic, logical copies
and elapsed time separately to avoid charging cache misses twice.

**Calibration boundary.** Measure source CPU, envelope parsing, CRC and
inflation, length traversal, split copying, bounds, field work and
consumption separately. Charge envelope parsing to `R`, CRC to `I`, split
copying to `F` and bounds to `V` in the proposed split. If bounds run on
the framer, transfer that cost to its inline term. Count synchronization
and cross-core transfers separately before folding them into measured
service. For skew, record distributions by bytes, row count, CIGAR count
and auxiliary payload. Two files of equal size can contain very different
amounts of work.

## How to evaluate a design

### Boundaries in BlazeSeq

| Code boundary | Responsibility | Reuse outside BAM |
|---|---|---|
| [io/bgzf](../blazeseq/io/bgzf.mojo) and [backend](../blazeseq/io/bgzf_backend.mojo) | Envelopes, decoders, member ordinals, bounded verified output and ordered byte adapter | BGZF SAM and other BGZF readers can reuse a byte adapter. |
| [io/buffered](../blazeseq/io/buffered.mojo) | Preserve the byte-stream fallback. Keep any stable block access beside it. | A refill, buffer growth or compaction must never invalidate outstanding borrows. |
| [bam/reader](../blazeseq/bam/reader.mojo) | Header, length walk, split-body assembly, record positions and ordered failures | BAM-specific. SAM and FASTQ require their own framing. |
| [bam/decode](../blazeseq/bam/decode.mojo) and [alignment/record](../blazeseq/alignment/record.mojo) | One existing implementation of bounds, field checks, retention and decoding | Both the scalar path and batch workers call the same field machinery. |
| [alignment/reader](../blazeseq/alignment/reader.mojo) | Preserve the scalar `Alignment`-based consumption and ownership rules | Reconsider a shared batch interface only after a second format exercises it. |

Ordinary gzip has no BGZF member directory. Do not layer a second pool
on [rapidgzip](../blazeseq/io/parallel.mojo). Reusable ideas include
budget accounting, ordered completion, cancellation and scoped borrows.
A common scheduler for every parser is outside this decision.

### Tests and measurements before adoption

| Gate | Comparison | Reject or revise if |
|---|---|---|
| 1 · Lifetime | Transfer and destroy reader, owner and batch. Compile-fail escaped borrows. Force early drop while work is stalled. | Any dangling span, late write after reuse, leak or unjoinable worker. |
| 2 · Equivalence | Compare all five scalar paths with one worker. Force reverse completion, splits at every length byte, empty members, missing EOF, corrupt CRC, invalid IDs, long CG, MM, typed arrays and deferred errors. | Order, valid prefix, diagnostics, position or destination on failure changes. |
| 3 · Progress | Tiny windows, one worker available, a slow first job, held views, oversized rows, exhausted output, long blocking input and cancellation at each wait. | Budget violation, deadlock, starvation, or invalid row rejected at a different stage. |
| 4 · Isolate cost | At equal cores and bytes compare current barriers, rolling BGZF with the same copy, direct member spans, inline fields, then shared versus fixed scheduling over identical descriptors. | A gain disappears when storage, verification, output and consumer are matched. |
| 5 · Transfer | Repeat with short, long, dense, tag-heavy and split-heavy reads, a real filter, retained owners and full decode. Include 1/2/4/6/8 cores, then single-socket and selected cross-socket points. | The chosen default loses consistently to a simpler path on its target workload. |

Use [the existing suite](../benchmark/alignments/suite/README.md)
and the [Phase 2 workload definitions](../benchmark/alignments/suite/compact-layout.md).
Separate whole-file, pre-inflated and resident-work timings. Report time
to first record and first batch, sustained records/s, CPU seconds per
million records, p99 delivery wait, bytes copied, peak live and reserved
bytes by category, queue stalls, RSS and cancellation latency. Check
logical output and aggregate counts outside timing. Repeat interleaved
runs and show dispersion. No tuning threshold follows from the C++ probes.

## Complete designs

### A. Parallel BGZF

```text
caller reads → bounded inflation workers → ordered BGZF bytes
      ↑                                         ↓
      └──── scalar consumption ← current BamReader buffer
```

- **Build** a rolling member window under the existing scalar API. The
  caller submits work as slots free up and consumes the next verified
  member. Keep the extra decoded-buffer copy, all field work and
  `read_into` on the caller. At eight total cores test seven inflaters.
- **Cost** is a member ring, decoder state and the existing scalar buffers.
  No result ranges or public batches are needed. Long caller pauses stop
  admission. Full decoding and pileup can saturate the caller.
- **Choose A** for the smallest change or if overlapping BGZF closes
  the target gap. Its ordered member engine can support B or C later.

### B. Shared workers

```text
compressed members → [pool: inflate + CRC] → ordered member cursor
                                                     ↓
                                          one BAM length cursor
                                                     ↓
                   [same pool: range work] ← complete ranges
                              ↓
                    ordered delivery → application
```

- **Scalar** chooses the owner operation on demand. Encoded batches
  expose views over stable input. Inline cheap bounds unless offloading
  improves measured throughput.
- **Decoded** transfers the reader. Workers fill exclusive pooled ranges
  and the waiting caller can help. A retained batch owns the completed
  ranges. The next batch may already be in progress.
- **Cost** includes two job kinds, a common byte budget, independent slot
  release, cancellation and arbitration. Compare caller framing with
  a separate framer under the same total core budget. Verify overlap
  with inflation before choosing window sizes.

### C. Dedicated stages

```text
source → p inflaters → ordered framer → w field workers → ordered caller
          input quota                    output quota
```

- **Build** the same framing, borrow rules and typed output as B. Assign
  workers and minimum capacity to stages for the duration of a scan. Start with
  the two best dedicated splits from D8. On a scan-only workload, collapse
  field workers into the framer if that ranks better.
- **Cost** is separate provisioning and idle capacity when the workload
  shifts. In exchange, a field backlog cannot take every inflater.
  Explicit placement simplifies testing a second socket.
- **Choose C** for recurring workloads with measured stage ratios, or
  when B's scheduling and locality costs exceed the benefit of sharing.

**Decision.** B is the target architecture. Use A to isolate
the value of overlapping BGZF and C to measure the cost of sharing. If A
meets the workload goal, stop there. If C consistently wins at the same
budget, B's storage and publication design still applies. The choice of
execution policy need not force a new public record type.
