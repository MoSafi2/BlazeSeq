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

Checked calls raise on failure. Ordinary single-reader loops print a diagnostic and stop.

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

Checked FASTQ methods return an optional value at clean EOF and raise `ParseError` on failure. Use `next_record()` or `next_batch(4096)` for owned results. Ordinary single-reader loops print a diagnostic and stop on error because the iterator protocol cannot forward typed parse errors. Use checked reads when completeness matters.

For reusable storage, call `reader.read_into(record)` or `reader.read_into(batch)`. A false result leaves previous contents intact. After a later record fails, a batch keeps the successful prefix of the current read. The reader's `batch_size` limits records per read. The batch constructor's `capacity`, `avg_id_length` and `avg_read_length` only reserve space.

For gzip input, a checked batch read keeps complete rows already added to the batch. A failed decompression call contributes no new bytes. The number of rows available before a checksum error can therefore depend on buffer size. A retained row alone does not establish that its gzip member passed validation.

## Read paired files

```mojo
from blazeseq import PairedFastqReader

def main() raises:
    with PairedFastqReader("R1.fq.gz", "R2.fq.gz", threads=4) as pairs:
        for left, right in pairs:
            print(left.id(), right.id())
```

Advance both mates together through the scoped loop or `reader.next_view()`. The individual readers and completion state are private. The pair scope checks counts only. Leaving early reports incomplete traversal without draining either input. Direct `while case .some(pair) = reader.next_view()` checks counts when driven to exhaustion. Pair errors identify the shorter side and position.

The path constructor probes content. One thread selects streaming zlib for gzip, zero selects automatic parallelism, and larger budgets allow rapidgzip-mojo 0.2.0 on seekable gzip. Plain input ignores the budget. Pipes stay serial. Paired files share one budget. Python exposes `blazeseq.reader(path, threads=1)` and raises exceptions on malformed records.
