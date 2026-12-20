---
title: Introduction
description: High-performance bioinformatics I/O for Mojo with zero-copy parsing and GPU-ready data flows.
---

## High-Performance Bioinformatics I/O for Mojo

[GitHub](https://github.com/MoSafi2/BlazeSeq) · [API Reference](/api/blazeseq/) · [PyPI](https://pypi.org/project/blazeseq/)

## Migrating to Mojo 1.3

Use Mojo 1.3 or newer and MAX 26.8 or newer. From a checkout run `pixi install`, then `pixi run mojo run -I . examples/checked_fastq.mojo tests/test_data/fastq_parser/example.fastq`.

| Previous type | Import from `blazeseq` |
| --- | --- |
| FastqParser | FastqReader |
| FastaParser | FastaReader |
| FaiParser | FaiReader |
| BedParser | BedReader |
| Gff3Parser | Gff3Reader |
| GtfParser | GtfReader |

Format modules now end in `.reader`. The byte-source trait is still `Reader`. Both FASTQ and FASTA drop `ParserConfig`. Use named compile-time flags such as `check_ascii=True`. FASTQ also accepts `check_quality` and `grow`. Pass size limits and the quality schema at runtime.

### Read a file

```mojo
from blazeseq import FastqReader

def main() raises:
    var reader = FastqReader("reads.fastq")
    for record in reader.records():
        print(record.id(), len(record))
```

Owned records pack all three fields together. For a borrowed view use `for index, row in reader.views().enumerate()`. Finish using the view before advancing. Borrowed `.zip()` stops with the shorter input. It cannot verify matching counts.

### Propagate errors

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

### Read paired files

```mojo
from blazeseq import PairedFastqReader

def main() raises:
    with PairedFastqReader("R1.fq.gz", "R2.fq.gz", threads=4) as pairs:
        for left, right in pairs:
            print(left.id(), right.id())
```

The pair scope checks counts only. Leaving early reports incomplete traversal without draining either input. Direct `while case .some(pair) = reader.next_view()` checks counts when driven to exhaustion. Pair errors identify the shorter side and position.

The path constructor probes content. One thread selects streaming zlib for gzip, zero selects automatic parallelism, and larger budgets allow rapidgzip-mojo 0.2.0 on seekable gzip. Plain input ignores the budget. Pipes stay serial. Paired files share one budget. Python exposes `blazeseq.reader(path, threads=1)` and raises exceptions on malformed records.
