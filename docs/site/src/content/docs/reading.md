---
title: Read sequencing files
description: Choose a record lifetime and handle parsing failures.
---

| Goal | Checked call | Ordinary iteration |
| --- | --- | --- |
| Inspect fields before advancing | `reader.next_view()` | `reader.views()` |
| Keep an independent record | `reader.next_record()` | `reader.records()` |
| Process a group of FASTQ reads | `reader.next_batch(4096)` | `reader.batches()` |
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

## Work with FASTQ batches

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

## Other readers

FASTA, FAI, BED, GFF3, GTF and delimited files share the checked single-record
API. Replace bare iteration with `.views()` or `.records()`. Replace
`read_view()`, direct `__next__()` calls and EOF exceptions with a checked loop.

```mojo
from blazeseq import BedReader

def main() raises:
    var reader = BedReader[6]("peaks.bed.gz")
    while case .some(row) = reader.next_view():
        print(row.chrom(), row.chrom_end())
        row.validate()
```

Paths detect gzip from bytes and accept `threads`, `capacity` and
`max_capacity`. Injected readers supply the bytes as given. Wrap compressed
sources in `GzipReader`. Opening can fail before the first read.

- `next_view()` checks row structure. Numeric conversions and annotation parsing happen when requested. A scan that reads only chromosome names can succeed even when a score is invalid.
- `validate()` checks every standard field and cross-field constraint. `to_record()` validates and copies a view into independent storage. Use the view and all derived spans before advancing. Calling `.copy()` on a view copies the borrow.
- `next_record()` validates and returns an owned record. Both checked reads return `None` at clean EOF. `read_into(record)` returns true on replacement and false at EOF. The previous record survives EOF or failure. Nested attributes and block lists can still allocate.
- A checked read failure raises `ParseError` and ends normal reading. An accessor error belongs to the current view. An ordinary loop prints a diagnostic to stderr and stops on a fetch failure. It can leave partial results. Errors inside the loop body propagate to the caller. Use checked reads for conversions and integrity checks.

### Choose the format

| Input | Migration | Behavior |
| --- | --- | --- |
| Delimited | `DelimitedReader("table.csv", delimiter=44, has_header=True)` | Use `header()` for the owned header. This is unquoted single-byte splitting. Blank lines are skipped. Empty fields, trailing separators and columns beyond inline capacity survive conversion. |
| FAI | `var index = FaiReader("ref.fa.fai")` then `var entries = index.collect()` | Five columns for FASTA or six with a quality offset. Accessors such as `length()` check signed 64-bit bounds. Full checks include nonempty names and line geometry. |
| BED | `BedReader("sites.bed")` or `BedReader[12]("genes.bed")` | Select 3–9 or 12 standard columns at compile time. The default reads BED3. Use `extra(0)` for the first opaque extra. BED6+4 uses `BedReader[6]`. Coordinates are zero-based and half-open. Empty intervals have no closed extent. |
| GFF3 | `Gff3Reader("genes.gff3")` then `row.attributes().get("ID")` | Nine columns. Version and sequence-region directives are consumed as metadata. `sequence_regions()` exposes regions seen so far. A standalone `##FASTA` or a sequence header ends feature reads permanently. CDS (including `SO:0000316`) requires phase 0, 1 or 2. |
| GTF | `GtfReader("genes.gtf")` then `row.attributes().get_all("tag")` | Nine columns. Gene records can omit transcript IDs. Repeated tags, quoted semicolons, escaped characters and unquoted values are supported. |
| FASTA | `FastaReader("ref.fa")` then `row.definition()` | `id()` includes the description. `definition()` splits at whitespace. Contiguous sequences use reusable storage and omit line endings. Ambiguous bases and protein symbols are accepted. |

BED and delimited inputs require the same total width as the header or first
data row. Use `BedReader[6, flexible=True]` or `DelimitedReader[flexible=True]`
for varying widths. A BED6 row still needs six columns. Tabs preserve spaces
inside a BED name. Rows without tabs can use spaces as separators.

Both annotation formats use one-based inclusive coordinates. A default GFF3
or GTF record has an empty interval with no endpoint positions until a
successful read supplies coordinates. GFF3 `seqid()` returns the decoded string used by
owned records and sequence-region declarations. Use `raw_seqid()` on a view
to borrow the original field without decoding it.

Attribute `get()` stops at the first matching value. A malformed suffix can remain
unread. Use `get_all(key).next_value()` or `items().next_item()` on a mutable
cursor for checked traversal. Ordinary cursor loops have the same diagnostic
behavior as reader loops. GFF3 splits lists before decoding percent escapes.
`items()` yields each key and its decoded field value. Use `get_all()` for
individual list values. `attributes().to_owned()` checks the whole column and builds an
independent `AttributeIndex` for repeated `get()` and `get_all()` calls.

### Genomic coordinates

`Position` counts bases from one. `Interval` stores zero-based, half-open
boundaries. `Region` owns the reference name and an interval in `bounds`.
For example, `Interval(Position(11), Position(20))` equals `Interval(10, 20)`.

| Input for bases 11 through 20 | Native access | `interval()` |
| --- | --- | --- |
| BED | `chrom_start()` = 10, `chrom_end()` = 20 | [10, 20) |
| GFF3 and GTF | `start()` = 11, `end()` = 20 | [10, 20) |
| SAM POS 11 or BAM offset 10 with 10M | `start()` = 10, `start_position().value().get()` = 11 | [10, 20) when mapped |

On BED, GFF3 and GTF views, call `to_region()` to keep a region beyond
the next read. Owned records store it as `record.region`. A GFF3 region
uses the decoded sequence name. Use `view.intersects(region)` or `record.region.intersects(region)` to check the
reference as well as the boundaries. A BED interval [10, 10) is empty,
has no endpoint positions and intersects nothing. Use `interval.start_position()` and `interval.end_position()` for the first and last bases. A missing thick interval
returns `None`. Equal thick bounds yield an empty interval. GFF3 and GTF coordinates are inclusive, so 11 through 11
covers one base. A dot denotes `Strand.Unstranded` and GFF3 permits
`?` for `Strand.Unknown`.

### Strict profiles

Use the compile-time `strict=True` option for additional local checks.
GFF3 requires an initial version 3 directive and rejects repeated versions
and duplicate sequence-region identifiers.
GTF requires nonempty gene and transcript IDs on every feature, including
genes. Strict GTF also requires a frame on `CDS`, `start_codon` and `stop_codon`
features. Both reject empty required text fields. FAI rejects whitespace in names
and zero line geometry. BED checks printable chromosome names. FASTA checks
identifiers, ASCII and sequence whitespace. `check_ascii=True` selects just
the FASTA ASCII check. These profiles do not check reference consistency,
feature graphs or biological alphabets.

### Stream FASTA sequences

```mojo
from blazeseq import FastaReader

def main() raises:
    var reader = FastaReader("genome.fa.gz", capacity=65536, max_capacity=65536)
    while case .some(header) = reader.next_header():
        if header == "skip":
            reader.skip_sequence()
            continue
        print(header)
        var size = 0
        while case .some(chunk) = reader.next_chunk():
            size += len(chunk)
        print(size)
```

Consume chunks through `None` or call `skip_sequence()` before advancing.
A premature advance raises and leaves the unread sequence available.
Skipping still checks input errors. Headers, including any leading
indentation, must fit the configured line limit. Streaming handles unwrapped
sequences longer than that limit.
Contiguous reads require the entire sequence to fit `max_capacity`.
