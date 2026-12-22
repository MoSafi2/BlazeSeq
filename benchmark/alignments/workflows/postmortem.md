# Phase 3 postmortem · selective sequential BAM

[Workflow measurements](README.md) · [Phase 3 decision record](../../../docs/alignment-phase3.md) · [Earlier scan and decode tests](../suite/batches.md)

This analysis covers the grouped reader at `9632a9ce`. See the [paired rerun](README.md) for the rolling implementation.

## What failed

We used parallel materialization as the headline test of a general reader. It exercises a scheduling path that none of the six selective workflows uses. We also let a change in **how long the user can retain data** select a different **inflation scheduler**. A comparison of views and batches therefore changes two things at once. The existing timings cannot tell us the cost of retaining a batch.

The [previous scan](../suite/batches.md) already showed a wide four-core gap between views and batches. On chr11 the times were 1,188 and 572 ms. On RNA they were 305 and 131 ms. Those files and consumers differ from the current ones. The recurring signal is the traversal gap.

## Two distinct problems

1. **Four-core views.** Batches are 1.81–3.60× faster on identical handlers. Views average 2.46–2.69 busy cores and batches average 3.27–3.85. More CPU utilization alone cannot explain the gap. On RNA MAPQ, median total CPU time is also much higher for views. Joining groups, runtime overhead, extra buffering and per-row work need separate attribution.
2. **Scaling beyond four.** Compare these medians with the [earlier run](historical.csv). ATAC flags took 1.054 s at four and 1.077 s at eight. RNA junctions took 2.576 and 2.538 s. ONT HP1 fell from 1.803 to 0.798 s. These were separate runs, so interpret small differences as a plateau. The flat short-read times alongside the ONT improvement are consistent with an exposed per-record bottleneck. They do not prove which function dominates.

Four-core batches beat HTSlib on all six medians. Against noodles the largest deficit is RNA junctions at 14.2% more time. The ONT differences are about 1%. These findings support retaining the batch path as a control.

## Trace of the current code at 9632a9ce

```text
next_view()
  caller   fill compressed slots → parallelize + join → drain group through buffer
                                                     → frame + scan + user work
  workers                         inflate group       | no next group in flight |

batches()                         ┌── bounded inflation jobs ──┐
  caller   admit members ─────────┘                            ↓
           wait for head → frame window → store bounds → emit → user work → repeat
  workers  inflate pending members while the caller works, then wait for admission

batches[decoded=True]()
  caller   same ordered input + framing → submit ranges → deliver in order
  workers  inflate members and materialize decoded ranges
```

- **Views.** [BgzfReader._batch](https://github.com/MoSafi2/BlazeSeq/blob/9632a9ce/blazeseq/io/bgzf.mojo#L328) joins a group before publishing the first member. The [BAM reader](https://github.com/MoSafi2/BlazeSeq/blob/9632a9ce/blazeseq/bam/reader.mojo#L285) consumes through a buffered stream. Every refill group inserts a barrier. The group size and overhead change with worker count.
- **Encoded batches.** [Admission and retirement](https://github.com/MoSafi2/BlazeSeq/blob/9632a9ce/blazeseq/bam/batch.mojo#L368) are caller-driven. At four workers the ring has eight member slots. The [pool](https://github.com/MoSafi2/BlazeSeq/blob/9632a9ce/blazeseq/io/_pool.mojo#L166) has three background workers. The caller can claim the required queued head, or sleep if a worker owns it. While the application holds control, no new input is submitted.
- **Storage.** The [framer](https://github.com/MoSafi2/BlazeSeq/blob/9632a9ce/blazeseq/bam/batch.mojo#L102) stitches split records, scans bounds and appends a descriptor per row. Ordinary records borrow inflated bytes. [Retirement](https://github.com/MoSafi2/BlazeSeq/blob/9632a9ce/blazeseq/bam/batch.mojo#L419) moves the output allocation into a retainable window. Refilling an emptied slot resizes its replacement output. Iteration then revisits descriptors. These are candidate costs. No profile here attributes a percentage to allocation, ARC or bounds checks.
- **Decoded batches.** Only [decoded traversal](https://github.com/MoSafi2/BlazeSeq/blob/9632a9ce/blazeseq/bam/batch.mojo#L508) dispatches field jobs. Moving more work to this lane does nothing for a consumer using flags, MAPQ, a CIGAR iterator or an HP lookup through an encoded view.

## What the model missed in the decision

The [D8 model](../../../docs/alignment-phase3.md#d8-sizing) already distinguishes inline and pooled work. We should have evaluated the inline case separately before selecting a default. For a common input interval let `C` be caller CPU service for source, framing, bounds, delivery, application and scheduling. Let `I` be inflation CPU service. Ignore startup, output tails and contention for this lower bound.

```text
Encoded batches, four cores, caller can assist
    T ≥ max(C, (C + I) / 4)

If caller never assists
    T ≥ max(C, I / 3)

Grouped views, idealized exclusive drain and inflate phases
    T ≥ C_view + I / 4
```

The first bound follows from total CPU work and one serial caller. For the grouped path, measure join and barrier delay separately. Do not equate `C_view` and `C`. Neither total process CPU time nor a warm file cache establishes the caller's service time. A warm source still requires reads and compressed input handling.

On this corpus, ATAC and RNA require roughly 26–27 million records per compressed GB. ONT requires about 0.31 million. A 10 ns per-record cost adds 301 ms on ATAC, 644 ms on RNA and 7 ms on ONT if fully exposed on the critical path. This is sensitivity arithmetic, not attribution. The files also differ in compression and content.

## Drawing board

Keep the public distinction between an ephemeral view and a retainable batch. Make scheduling an independent decision. Preserve ordered errors, split records, early exit, lifetime checks, memory bounds and virtual positions. No change to decoded storage follows from this analysis.

| Candidate | What runs on the caller | What changes | Main risk |
|---|---|---|---|
| A · Rolling BGZF for both | Same buffered view parser or existing batch framer | Replace only the grouped join with bounded ordered inflation for views. Recycle buffers when no longer borrowed. | Extra queue work and correct tell/seek with read-ahead. |
| B · Shared framed windows | Consume one row or a retained slice of the same window | Both APIs traverse the existing encoded window machinery. | Views pay descriptor and retention costs. Refill and partial consumption must preserve positions. |
| C · Independent ordered framing | Consume prepared windows | A dedicated producer admits input, retires members and frames while the caller consumes. At four cores budget two inflaters, one producer and one caller. | Loses inflation capacity on long reads, adds a handoff and bounded backpressure. |

**First experiment to discuss** is A with the same buffered parser, validation and consumer as today's views. It isolates the scheduler change. B is a separate control for storage. C is justified only if caller service still dominates after A and B. An arbitrary ordered user loop cannot safely be parallelized by a reader.

Before implementation, profile the existing paths with four physical cores and identical handlers. Attribute on-CPU time by thread, record join/wait time, count admissions, empty slots, buffer replacements and split records, and measure how often the consumer drains the queue. Use ATAC flags, RNA junctions and ONT HP1 as contrasting cases. Keep the other three as cross-checks. Compare both APIs against the same peers and retain CPU and RSS alongside wall time. No prototype or additional profiling is included here.
