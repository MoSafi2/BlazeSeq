---
title: Read FASTQ
description: Choose a record lifetime and handle parsing failures.
---

| Goal | Checked call | Ordinary iteration |
| --- | --- | --- |
| Inspect fields before advancing | `reader.next_view()` | `reader.views()` |
| Keep an independent record | `reader.next_record()` | `reader.records()` |
| Process a group of reads | `reader.next_batch(4096)` | `reader.batches()` |
| Reuse an existing record or batch | `reader.read_into(value)` | Use a `while` loop |

Checked calls raise on failure. Ordinary single-reader loops write a diagnostic to standard error and stop.

## Read a file

```mojo
from blazeseq import FastqReader

def main() raises:
    var reader = FastqReader("reads.fastq")
    for record in reader.records():
        print(record.id(), len(record))
```

Owned records pack all three fields together. For a borrowed view use `for index, row in reader.views().enumerate()`. Finish using the view before advancing. Borrowed `.zip()` stops with the shorter input. It cannot verify matching counts.

## Propagate errors

```mojo
from blazeseq import FastqReader

def main() raises:
    var reader = FastqReader[check_ascii=True, check_quality=True](
        "reads.fastq.gz", schema="sanger", threads=4, capacity=262144
    )
    while case .some(row) = reader.next_view():
        print(row.id(), len(row))
```

Checked FASTQ methods return an optional value at clean EOF and raise `ParseError` on failure. Use `next_record()` or `next_batch(4096)` for owned results. Ordinary single-reader loops write a diagnostic to standard error and stop on error because the iterator protocol cannot forward typed parse errors. Use checked reads when completeness matters.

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
The same keyword arguments work in Python. A record exceeding the limit
fails the checked read. These limits are separate from batch allocation
hints and GPU pinned memory limits.

The compile-time `grow` flag and FASTQ `has_more()` were removed. Test
the result of `next_view()`, `next_record()` or `next_batch()` directly.
In Python, iterate over the reader or use `next(reader, None)`.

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

Python exposes the same single-reader setting through
`blazeseq.reader(path, threads=1)` and raises exceptions on malformed records.
