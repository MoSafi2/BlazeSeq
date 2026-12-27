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
| `DeviceBamBatchView(data, offsets).row(i)` | Check one record on device and borrow native fields. See the [field benchmarks](../benchmark/alignments/gpu/README.md). |
| `DeviceBamGather(ctx).gather_into(ctx, src, ids, count, dst)` | Gather complete records by batch-local Int64 row ID. Preserve order and duplicates, rebuild offsets and return required byte capacity. See the [benchmark](../benchmark/alignments/gpu/README.md). |
| `writer.write_raw(batch, ctx)` | Queue the active prefixes, retain source allocations and wait on the previous event before CPU writing. CPU writes, flush and close drain pending output. |
| `writer.device_batches(ctx)` | Bind the context for the same two-slot download staging. Submit the current transfer before writing the previous batch. Flush and scope exit drain the last batch. |
| `writer.write_raw(batch)` | Accept a BamBatch or BamBatchView, complete deferred checks for each row and update the optional BAI or CSI. An error may leave earlier rows accepted. |

Keep borrowed storage immutable while views exist, including through other GPU handles. After a kernel changes a buffer, wait for completion before reading it and construct a fresh checked view. Device buffers carry no claim that application-modified bytes are valid. CPU and GPU transfer preserve the reader's deferred validation. Host framing alone does not ensure semantic validity. A caller that needs validated input before computation should validate each row first.

## Device lifetimes and error handling

The reader uses two bounded pinned slots. CPU framing publishes an upload on the caller's stream and records an event before reusing a slot. GPU framing must learn the number of complete records first. It waits for the framing result and carries incomplete bytes forward. The CPU still checks and inflates BGZF members.

Use `next_batch()` for independent ownership. Retained batches consume caller memory. For steady-state reuse, `read_into(dst)` keeps the last successful result on EOF or input errors. GPU framing alternates two device buffer pairs per reused destination to isolate unverified bytes. Read the current handles after each success. After a device transfer failure discard the affected destination. After a pinned capacity error increase the limit and retry on the same stream.

The writer retains the source allocation until its download completes. Queue work on the same context or order streams explicitly. Check for delayed errors at flush or scope exit. A failure can leave a valid prefix in the file.

## Research and scope

The [current benchmarks](../benchmark/alignments/gpu/README.md) cover transfer, framing, field access, gathering and end-to-end output. The [research archive](https://github.com/MoSafi2/BlazeSeq/tree/8ab0d74b6b214e632801738507a6ecc5dfe248c3/benchmark/alignments/gpu) preserves raw measurements and superseded prototypes.

- **Framing.** A BGZF boundary may land inside a BAM record. The optional GPU path checks speculative boundaries against the record-length chain and retries ambiguous regions locally. CPU framing remains the default.
- **Compression.** The nvCOMP experiments explored GPU BGZF codecs. The public path uses CPU codecs, preserving the existing integrity checks and support for systems without CUDA.
- **Selection and ordering.** Gather accepts application-supplied row IDs, including duplicates. Sorting, filtering policies, pileup aggregation and FASTQ conversion policy belong to applications. The [example](../examples/bam_gpu_pileup/README.md) demonstrates one such use.
