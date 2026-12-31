# FASTQ

Use `FastqReader` for one file and `PairedFastqReader` when an extra record
in either mate must fail the scan. The reader expects four lines per read.
A wrapped sequence or quality string is invalid. The sequence and quality
must have the same length.

## Read and check a file

For input with Phred+33 qualities, enable both byte checks as follows.

```mojo
from blazeseq import FastqReader

def main() raises:
    var reader = FastqReader[check_ascii=True, check_quality=True](
        "reads.fastq.gz", schema="sanger", threads=4, capacity=262144
    )
    while case .some(row) = reader.next_view():
        print(row.id(), len(row))
```

The Sanger schema interprets `!` as Phred 0 and `I` as Phred 40.
The schema is a property of the input. A plausible range of bytes alone
cannot identify the scale. Set `check_quality=True` to check against the
selected schema. Use `check_ascii=True` for the ASCII check.

Finish with `row.id()`, `row.sequence()` and `row.quality()` before the next
read. `FastqRecord(row)` copies all three fields. See the [length filter](README.md#keep-selected-reads)
for a case where only some rows need a copy.

## Decode quality scores

`quality()` preserves the original ASCII bytes. With `schema="solexa"`,
`phred_scores()` converts Solexa log odds to the nearest integer Phred
score on demand. For example, `;` encodes Solexa −5 and converts to Phred 1.
The same conversion applies after copying or downloading a record.
Illumina 1.3 and Solexa both use offset 64 but cannot share a batch.

The explicit `phred_scores(offset)` overload interprets bytes as Phred
with the supplied offset. It raises if a byte is below that offset.
Use the no-argument overload for schema-aware decoding.

## Read paired files

```mojo
from blazeseq import PairedFastqReader

def main() raises:
    with PairedFastqReader("R1.fq.gz", "R2.fq.gz", threads=4) as pairs:
        for left, right in pairs:
            print(left.id(), right.id())
```

Advance both mates together through the scoped loop or `reader.next_view()`. The individual readers and completion state are private. The pair scope checks counts only. Leaving early reports incomplete traversal without draining either input. Direct `while case .some(pair) = reader.next_view()` checks counts when driven to exhaustion. Pair errors identify the shorter side and position.

For named pipes, have the producer open R1 followed by R2. The paired reader
opens both files in that order before reading either header. A producer
can wait until both pipes are open before writing. Opening them in reverse
order can block.

Equal record counts do not guarantee matching names. If names matter,
compare the two identifiers inside the loop using your instrument's mate
suffix convention. Zipping two independent readers stops at the shorter input.

## Work with FASTQ batches

Set a maximum row count when passing groups of reads to another function.
This example prints the batch size and the first identifier, then every
read length. The limit controls records, so two batches of long reads and
short reads can use very different amounts of memory.

```mojo
from blazeseq import FastqReader

def main() raises:
    var reader = FastqReader("reads.fastq")
    var batches = reader.batches(max_records=4096)
    while case .some(batch) = batches.next_batch():
        print(len(batch), batch[0].id())
        for row in batch:
            print(len(row))
```

Each batch owns its records. Indexing and iteration borrow rows until the
batch is mutated or destroyed. Use `batch.get_record(i)` for a separate
copy, or `writer.write(batch)` to write the entire batch in order.
`batches.read_into(dst)` reuses a destination with the same record limit.
A late CPU error raises immediately. Only the reusable destination exposes
the completed prefix. A GPU stream can return that prefix and raise on its
next call. Continue checked reads through EOF even after a short batch.

For reusable storage, call `reader.read_into(record)` or `reader.read_into(batch)`. A false result leaves previous contents intact. After a later record fails, a batch keeps the successful prefix of the current read. The reader's `batch_size` limits records per read. The batch constructor's `capacity`, `avg_id_length` and `avg_read_length` only reserve space.

For gzip input, a checked batch read keeps complete rows already added to the batch. A failed decompression call contributes no new bytes. The number of rows available before a checksum error can therefore depend on buffer size. A retained row alone does not establish that its gzip member passed validation.

## Read long records

A FASTQ reader needs space for a complete record, including the header,
sequence, separator, quality bytes and line endings. Each reader starts
at `capacity=256 * 1024` bytes. When a record fills the buffer before
completion, the reader doubles the capacity up to
`max_capacity=256 * 1024 * 1024` bytes. The buffer keeps its new size
for subsequent reads. Each mate grows independently.

For a fixed 1 MiB buffer, pass `capacity=1048576, max_capacity=1048576`.
The [Python reader](../python/README.md) accepts the same options. A record exceeding the limit
fails the checked read. These limits are separate from batch allocation
hints and GPU pinned memory limits.

## Budget gzip workers

BlazeSeq detects gzip from the input bytes. Opening a gzip file does not
automatically enable parallelism. Mojo and Python use the same default.

| Reader setting | Behavior for one seekable gzip file |
| --- | --- |
| `threads=1` or omitted | Decode serially with zlib. |
| `threads=N` with `N > 1` | Request N decompression workers from rapidgzip. |
| `threads=0` | Use the logical core count reported by Mojo as the budget. |

Plain input uses no decompression workers. Nonseekable gzip streams such
as pipes use serial zlib. If the rapidgzip library cannot load, BlazeSeq
reports the fallback on standard error and continues with zlib.

The budget applies to decompression. It does not cap total process threads
or reserve CPU time for later pipeline stages. Each independent reader
resolves `threads=0` separately. On a machine reporting 24 logical cores,
two such readers can request 48 workers in total. To share eight workers
between two independent readers, pass `threads=4` to each.

`PairedFastqReader` shares one budget across both inputs. With two seekable
gzip files, `threads=8` gives each mate four workers. An odd extra worker
goes to the left mate. A share of one uses serial zlib, so `threads=2`
keeps both mates serial. A plain mate takes no share. A nonseekable gzip
mate uses one share when the other mate can run in parallel.

## Write selected reads

This filter writes reads of at least 25 bases directly from borrowed views.
Use a fresh output path. Opening an existing file truncates it immediately.

```mojo
from blazeseq import FastqReader, open_writer

def main() raises:
    var reader = FastqReader("input.fastq")
    with open_writer("output.fastq.gz", level=3) as writer:
        while case .some(record) = reader.next_view():
            if len(record) >= 25:
                writer.write(record)
```

The reader detects gzip from the input bytes. The writer selects gzip for a `.gz` path. Use `compression=.plain` or `compression=.gzip` to override the suffix. The [unfiltered copy example](../examples/example_fastq_writer.mojo) checks for an existing file first.

Use checked reads for conversions. A malformed record raises an error and a healthy writer finishes the records already supplied. A readable gzip file can therefore contain only part of the input. Report success after the `with` block.

### Destinations and levels

Serial gzip accepts levels 0 through 9 and defaults to zlib's setting. Level 0 still creates a gzip
stream. Plain output ignores the level.

Pass an open `FileHandle` or a `List[Byte]` to borrow it instead. Both
default to plain bytes. Files remain open and lists retain their previous
contents with new bytes appended. Leave the destination untouched until
the scope exits.

```mojo
from blazeseq import FastqRecord, open_writer

def main() raises:
    var output = List[Byte]()
    with open_writer(output) as writer:
        writer.write(FastqRecord("r1", "ACGT", "IIII"))
    print(len(output))
```

Records include their own terminators. Strings and `write_bytes(span)`
receive no extra separators. Pass an ID without its FASTQ marker to the
three-field constructor. The four-line string constructor consumes one
leading marker. A record, view or batch can be reused after `write` returns.

### Flush and completion

Use `flush()` for midstream visibility. Automatic drains leave compression
running. `bytes_written()` counts source bytes acknowledged by the backend,
excluding pending bytes. Scope exit drains the buffer and finishes gzip
even on early return. A body exception takes precedence over errors during
cleanup. Failed output is terminal and may be partial. Check for success
after leaving the scope.

### Custom backends

For custom destinations implement `WriterBackend.write_once(mut self,
data: Span[Byte, _]) raises -> Int`. Return the number of source bytes
accepted synchronously. A nonempty span requires positive progress.
Optional `flush` and `close` hooks default to no-ops. Release resources
independently of successful completion. Use `with BufferedWriter(backend^)
as writer` or `with BufferedWriter(GzipEncoder(backend^)) as writer`.
A helper receiving the scoped handle can take `mut writer: WriterHandle[S]`
with `S: WriterBackend`.

## Send FASTQ to a GPU

Start with the [first kernel](gpu.md#compute-read-lengths) for a complete program.
Select the fields a kernel consumes before allocating its input. For example,
a base counter can omit names and quality strings. A quality filter may need
both sequence and quality at the same offsets.

`len(batch)` reads host metadata. Within a sequence view, `start(i)` and
`end(i)` give base offsets even when two reads share a packed word.
The end is exclusive.

### Choose a layout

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
The
`DeviceFastqBatch` name denotes `Fastq[Encoding.raw]`.

### Upload an existing CPU batch

`cpu.to_device(ctx)` uploads a complete raw batch. For a different layout,
pass the same type you would use for streaming. These calls wait for
completion and require a nonempty CPU batch.

```mojo
var device = cpu.to_device[Both[Encoding.dna2n]](ctx)
var sequences = device.copy_columns_to_host[Seq[Encoding.dna2n]](ctx)
print(len(sequences), len(sequences[0]))
```

### Bring data back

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
Use MAX copies for your own outputs, as in the [length kernel](gpu.md#compute-read-lengths).

### Direct buffer access

The first `num_records` entries of `ends` are exclusive cumulative base
offsets shared by sequence and quality. The first record starts at zero.
Use `id_ends` in the same way for identifiers. On a reused destination,
buffer capacity can exceed the current data. Use `seq_len` for the
logical base count and `total_id_bytes` for identifier bytes.

### Packed DNA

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

### Ownership and ordering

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
Adapter cleanup waits for outstanding uploads. It does not track caller work.

Standalone `FastqBatch.stage(ctx)` and `to_device(ctx)` remain synchronous.

### Capacity and failures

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
