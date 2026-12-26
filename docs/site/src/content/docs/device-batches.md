---
title: Stage FASTQ for a GPU
description: Choose FASTQ columns, control pinned memory and manage device batch lifetimes.
---

Use `reader.device_batches(ctx)` to read directly into pinned staging buffers.
The default uploads every FASTQ field with raw sequence bytes. BlazeSeq
enqueues transfers on the context stream. Your application launches kernels
and controls subsequent use of the device buffers.

```mojo
from blazeseq import FastqReader, Seq, Encoding
from max.gpu.host import DeviceContext

def main() raises:
    with DeviceContext() as ctx:
        var reader = FastqReader("reads.fastq.gz")
        var batches = reader.device_batches[Seq[Encoding.dna2n]](ctx)
        while case .some(batch) = batches.next_batch():
            print(batch.num_records, batch.seq_len)
```

The example prints host metadata. Reading that metadata requires no
device synchronization. See `examples/device_batches.mojo` for a checked
transfer and download.

## Choose a layout

| Type parameter | Device buffers |
| --- | --- |
| `Full[Encoding.raw]` | `sequence_buffer`, `qual_buffer`, `ends`, `id_buffer`, `id_ends` |
| `Seq[Encoding.dna2]` | `sequence_buffer`, `ends` |
| `Qual` | `qual_buffer`, `ends` |
| `Both[Encoding.dna2n]` | `sequence_buffer`, `qual_buffer`, `ends` |

All sequence-bearing layouts accept raw, DNA2 or DNA2N. Quality and ID
bytes stay unchanged. Reader validation includes fields omitted from the
upload. Only complete batches support `copy_to_host(ctx)` and
`to_records(ctx)`. Both synchronize and decode packed sequences to ASCII.

The first `num_records` entries of `ends` are exclusive cumulative base
offsets shared by sequence and quality. The first record starts at zero.
Use `id_ends` in the same way for identifiers. On a reused destination,
buffer capacity can exceed the current data. Use `seq_len` for the
logical base count and `total_id_bytes` for identifier bytes.

## Packed DNA

DNA2 accepts uppercase A, C, G and T. DNA2N also accepts N. Each group of
32 bases occupies two adjacent UInt32 words holding the low and high
code bits. Base zero occupies bit zero. Codes for A, C, G and T are 0,
1, 2 and 3. DNA2N adds a third word with a set bit at each N and zero
base bits there. Other symbols raise an error.

Groups continue across records. Only the final group of the batch is
padded, with zero bits. For example, 33 bases occupy four DNA2 words or
six DNA2N words. Use the logical count to exclude padding. On the host or
inside your kernel, construct `PackedDnaView[Encoding.dna2n, _](words,
length, start=offset)` from a span of all live words. Indexing returns
ASCII, `code(i)` returns 0 through 4, and `is_unknown(i)` identifies N.

## Ownership and ordering

Each `next_batch()` produces independent device storage. You can retain
these batches across adapter advances. A plain loop such as
`for batch in reader.device_batches(ctx)` prints a diagnostic and stops
on failure. Use the checked methods when completeness matters.

To reuse the first allocation, move it out of its optional result and
pass it back to the same adapter. The example uses a synchronous download
as the consumer. When using kernels, ensure that prior consumers have
finished with the destination before reuse.

```mojo
from blazeseq import FastqReader
from max.gpu.host import DeviceContext

def main() raises:
    with DeviceContext() as ctx:
        var reader = FastqReader("reads.fastq")
        var batches = reader.device_batches(ctx, max_records=1024)
        var first = batches.next_batch()
        if first:
            var dst = first.take()
            print(len(dst.copy_to_host(ctx)))
            while batches.read_into(dst):
                print(len(dst.copy_to_host(ctx)))
```

The destination must match the layout and encoding. Use the same context.
Copies of MAX handles can alias storage. Enqueue same-stream consumers
immediately. For other streams, record an event on the upload stream after
handoff and enqueue a wait on the consumer stream. Before reusing that
destination, make the upload stream wait for the consumer to finish.
Adapter cleanup waits
for outstanding uploads. It does not track caller work.

Standalone `FastqBatch.stage(ctx)` and `to_device(ctx)` remain synchronous.

## Capacity and failures

The adapter borrows the reader and alternates two lazy pinned slots.
The default `pinned_bytes` is 32 MiB total. Each slot can use half,
including endpoints and temporary replacement allocations. When growing a
column would exceed that budget while its old buffer is still live, the
adapter can submit the current batch early. It retries the pending row in
the next slot. Use the actual record count and endpoints for each batch.

Packed layouts process complete blocks of 256 KiB of ASCII bases while
filling the slot. A block can span records. The remaining suffix shares a
reusable pageable buffer that can retain extra capacity. Only the final
group of a batch needs padding. Scratch space, device storage, download
buffers and allocator overhead are outside the pinned limit.

A slot can return fewer than `max_records` complete rows. If the next row
cannot fit in an empty slot, the error gives its number, required bytes
and available bytes. Call `increase_pinned_limit(new_total)` and retry on
the same adapter. A pre-upload device allocation failure retains the
staged batch. Release unused device storage before retrying. Clean EOF
returns `None` or `False` and leaves a reusable destination unchanged.

A late input or encoding error delivers the complete prefix once, then
raises on the next checked call. A pinned allocation failure also keeps
the uncommitted row for retry. Once submission begins, a transfer failure
is terminal. Discard a potentially partially updated destination.
