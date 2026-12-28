---
title: Stage FASTQ for a GPU
description: Choose FASTQ columns, control pinned memory and manage device batch lifetimes.
---

Choose the FASTQ fields your kernel needs. BlazeSeq packs and uploads them
on the context stream. You choose the kernel, launch geometry and output.
See `examples/device_batches.mojo` for a complete 15-mer counter.

## Access a read in a kernel

```mojo
from max.gpu import global_idx
from max.gpu.host import DeviceContext

from blazeseq import Encoding, FastqReader, Seq

comptime Reads = Seq[Encoding.dna2n]

def lengths(reads: Reads.View, dst: MutPointer[Int64, MutUntrackedOrigin]):
    var i = global_idx.x
    if i < len(reads):
        dst[unsafe_offset=i] = Int64(len(reads[i]))

def main() raises:
    with DeviceContext() as ctx:
        var reader = FastqReader("reads.fastq.gz")
        var batches = reader.device_batches[Reads](ctx, max_records=4096)
        var dst = ctx.enqueue_create_buffer[.int64](4096)
        var host = ctx.enqueue_create_host_buffer[.int64](4096)
        while case .some(batch) = batches.next_batch():
            var n = len(batch)
            ctx.enqueue_function[lengths](
                batch.view(), dst, grid_dim=(n + 127) // 128, block_dim=128
            )
            ctx.enqueue_copy(
                host.create_sub_buffer[.int64](0, n),
                dst.create_sub_buffer[.int64](0, n),
            )
            ctx.synchronize()
            print(n, "reads, first length", host[0])
```

`len(batch)` reads host metadata. `batch.view()` borrows the live columns
for a kernel launch without downloading data. Guard the index in the
kernel. `reads.start(i)`, `reads.end(i)` and `reads.length(i)` use base
coordinates, including when reads share a packed word. The end is exclusive.

## Choose a layout

| Layout | Result of kernel indexing |
| --- | --- |
| `Seq[e]` | A raw byte span or a packed DNA view |
| `Qual` | Raw quality bytes |
| `Both[e]` | A row with `sequence()` and `quality()` |
| `Fastq[e]` | A row with `id()`, `sequence()` and `quality()` |

Use `Encoding.raw`, `Encoding.dna2` or `Encoding.dna2n` for `e`. Quality
and identifier bytes stay unchanged. Layouts with qualities expose
`quality_offset` and `is_solexa`. Validation still covers omitted fields.
The default `reader.device_batches(ctx)` delivers complete raw records.
Replace the former `Full[e]` spelling with `Fastq[e]`. The existing
`DeviceFastqBatch` name denotes `Fastq[Encoding.raw]`.

## Upload an existing CPU batch

`cpu.to_device(ctx)` uploads a complete raw batch. For a different layout,
pass the same type you would use for streaming. These calls wait for
completion and require a nonempty CPU batch.

```mojo
var device = cpu.to_device[Both[Encoding.dna2n]](ctx)
var sequences = device.copy_columns_to_host[Seq[Encoding.dna2n]](ctx)
print(len(sequences), len(sequences[0]))
```

## Bring data back

| Need | Call |
| --- | --- |
| Complete, writable CPU batch | `device.copy_to_host(ctx)` on `Fastq[e]` |
| List of independent FASTQ records | `device.to_records(ctx)` on `Fastq[e]` |
| All uploaded columns of a partial layout | `device.copy_columns_to_host(ctx)` on `Seq[e]`, `Qual` or `Both[e]` |
| A subset of a larger layout | `device.copy_columns_to_host[Qual](ctx)` on `Both[e]` or `Fastq[e]` |

Each call synchronizes and returns independent host storage. Complete
reconstruction decodes packed bases to ASCII. Column downloads keep packed
sequences packed and include only live endpoints. Select `Seq[e]`, `Qual`
or `Both[e]` from a complete batch. Use the original sequence encoding.
Indexing a downloaded column checks bounds and borrows its storage.
Use MAX copies for your own outputs, as in the length example above.

## Direct buffer access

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
