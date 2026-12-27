# BAM I/O primitives for CPU and GPU applications

BlazeSeq owns file formats, memory lifetimes, transfer, validation and index offsets. The application chooses records, order, work partitioning, reductions and temporary storage. A writer emits exactly the sequence the caller supplies. An indexed writer rejects out-of-order coordinates. It never repairs them.

## The shared representation

The unit passed between stages is a batch of complete native BAM records. Keep three boundaries independent.

| Boundary | Contents | May split a record? |
|---|---|---|
| BGZF member | Compressed bytes, compressed start, decoded length and integrity status | Yes |
| Decode window | Ordered decoded bytes, with carry into the next window | Yes |
| Record batch | Whole length-prefixed records and relative byte offsets | No |

The contiguous transport layout for N records uses a byte buffer and N + 1 signed 64-bit offsets. Offset zero is 0, the sentinel is the used byte count, and each half-open interval includes its four-byte little-endian length. A header and BGZF framing never appear in these buffers. Reference IDs are relative to the original dictionary. Carry that dictionary once per stream. Changing dictionary order requires an explicit application remap.

This layout permits repeated, omitted or reordered records without adding a sort or filter API. Applications can keep an index vector referencing immutable input while computing. They materialize a new byte stream only when needed. A vector index means a row in one retained batch, never an address or a global ID.

## Available in this branch

| Operation | Contract |
|---|---|
| `BamReader.batches()` | Consume a reader into retainable `BamBatch` owners. Use `next_batch()` for explicit error propagation. |
| `batch.encoded_size()`, `batch.copy_encoded_into(data, offsets)` | Pack straight into caller-owned spans, including pinned memory. Check capacities before writing. Copy the leading split record separately when present. |
| `BamBatchView(data, offsets)` | Borrow used prefixes only. Reject nonzero initial offsets, partial records, inconsistent lengths and trailing bytes. `encoded_record(i)` returns a framed slice. `row(i, header)` checks the field layout and returns a borrowed BamView. |
| `batch.to_device(ctx)` | Stage and upload a native BamBatch or retained slice synchronously. |
| `StagedBamBatch(batch, ctx)` | Own pinned bytes and offsets. `view()` borrows them. |
| `staged.to_device(ctx)`, `device.copy_to_host(ctx)` | Transfer both buffers on the caller's context. These convenience operations synchronize. Custom pipelines can reuse caller-owned buffers directly. |
| `BamReader.device_batches(ctx)` | Consume a reader and combine complete records into two bounded pinned slots. Use `next_batch()` for independent ownership or `read_into(dst)` for reuse on the context stream. |
| `DeviceBamBatchView(data, offsets).row(i)` | Check one record on device and borrow native fields. See the [field benchmarks](../benchmark/alignments/gpu/fields.md). |
| `DeviceBamGather(ctx).gather_into(ctx, src, ids, count, dst)` | Gather complete records by batch-local Int64 row ID. Preserve order and duplicates, rebuild offsets and return required byte capacity. See the [benchmark](../benchmark/alignments/gpu/gather.md). |
| `writer.write_raw(batch, ctx)` | Queue the active prefixes, retain source allocations and wait on the previous event before CPU writing. CPU writes, flush and close drain pending output. See [end-to-end results](../benchmark/alignments/gpu/async.md). |
| `writer.device_batches(ctx)` | Bind the context for the same two-slot download staging. Submit the current transfer before writing the previous batch. Flush and scope exit drain the last batch. See [measurements](../benchmark/alignments/gpu/staging.md). |
| `writer.write_raw(batch)` | Accept a BamBatch or BamBatchView, complete deferred checks for each row and update the optional BAI or CSI. An error may leave earlier rows accepted. |

Keep borrowed storage immutable while views exist, including through other GPU handles. After a kernel changes a buffer, wait for completion before reading it and construct a fresh checked view. Device buffers carry no claim that application-modified bytes are valid. CPU and GPU transfer preserve the reader's deferred validation. Host framing alone does not ensure semantic validity. A caller that needs validated input before computation should validate each row first.

The synchronous path is the reference implementation for correctness. Uploading every small reader batch separately incurs allocations and synchronization. The [resident measurements](../benchmark/alignments/gpu/resident.md) use experimental, specialized code and do not measure these convenience methods.

## How the experiments compose

| Application | BlazeSeq I/O | Application code |
|---|---|---|
| [Transfer and staging](../benchmark/alignments/gpu/README.md) | Pack the same layout into pageable or pinned spans and transfer it | Select buffer sizes, overlap work, measure bandwidth |
| [Direct compressed input](../benchmark/alignments/gpu/direct.md) and [inflation](../benchmark/alignments/gpu/inflate.md) | Frame and verify members, decode into host or device windows | Select a supported backend and resource budget |
| [Hybrid parsing](../benchmark/alignments/gpu/hybrid.md), filtering, GC, pileup | Supply encoded bytes, field access, CIGARs, reference intervals and indexed reads | Choose predicates, reductions, region scheduling and pileup statistics |
| [BAM to FASTQ](../benchmark/alignments/gpu/fastq.md) | Provide sequence, quality, flags, names and FASTQ output | Choose orientation, pairing, missing-quality and orphan policy |
| [GPU gathering](../benchmark/alignments/gpu/resident.md) | Preserve selected record bytes and rebuild boundaries in supplied order | Produce the selection or permutation |
| [Compression](../benchmark/alignments/gpu/encode.md) and indexing | Produce legal BGZF members, resolve virtual offsets and emit an optional sidecar | Choose a compression policy and deliver ordered batches |
| External sorting and datasets larger than VRAM | Read bounded batches, support independent streams and write explicit ordered output | Own runs, partition keys, merge frontiers, ties, spill format, scratch placement and cleanup |

The benchmark directory can contain complete applications as stress tests. Production modules must never import it. A useful dependency check is whether the same primitive serves a sequential rewrite and an application with arbitrary caller-selected order.

## Bounded streaming in this branch

The [device reader](../blazeseq/bam/device_reader.mojo) uses the existing ordered CPU reader and two reusable pinned slots. Each slot records an event after both copies. Reuse waits only for that event. A retained device batch never pins a reader slot. The caller limits the number of retained device batches or uses one destination repeatedly. Keep downstream work on the same stream, or explicitly coordinate other streams before consuming or reusing storage. See [measurements](../benchmark/alignments/gpu/upload.md).

## Next interfaces to stabilize

These are proposed contracts. The CUDA prototypes still use private internals.

1. **Device projection.** Add optional projected columns only when transfer benchmarks justify them.
2. **BGZF codecs.** Separate member framing from batched decode and encode. CPU and GPU implementations consume ordered member descriptors and return actual byte counts and per-member status. Preserve CRC, ISIZE, BSIZE, incomplete-member handling, EOF and error ordering. Keep libdeflate as the CPU default. Make nvCOMP an explicit optional provider with its own algorithm setting. Never silently weaken integrity checks. The snapshot requirement of the [direct GPU prototype](../benchmark/alignments/gpu/bam.md) must be resolved before accepting general input.
3. **Device compression.** Keep the CPU writer path available when adding an optional device codec. Gather into bounded output windows, carrying partial BGZF members across batches. Keep header serialization and a single final EOF marker under one writer. Return compressed member starts and decoded lengths to the host. Map record ends to virtual offsets in emission order, including exact block ends and partial flushes. Release index metadata as soon as its offsets resolve. The index builder retains coordinate-order checks across batches. A failed transfer or codec stops output and prevents successful index publication.

## Acceptance gates

Test interoperability with external readers, split length words, long CIGARs, missing fields, bad offsets and checksums, empty batches, index parity after flush, resource cleanup and delayed device failures. Check bounded memory using many more batches than slots. Compare CPU, host-staged GPU and resident GPU at matched validation, output and index settings. Measure cold initialization, steady state, complete elapsed time, memory and output size separately. Keep the reference CPU implementation usable without nvCOMP.
