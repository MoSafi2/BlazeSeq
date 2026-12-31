# Choosing a BlazeSeq API

BlazeSeq lets a Mojo program process sequencing files as a stream. You decide
which fields to inspect, how long to keep them and whether to send a group of
records to a GPU. Start with the format you have or follow the FASTQ example
below to see how those choices affect storage.

| Format | Reader | Output | Host batches | GPU batches | Indexed queries |
| --- | --- | --- | --- | --- | --- |
| [FASTQ](fastq.md) | `FastqReader`, `PairedFastqReader` | Plain or gzip | Single reader | Single reader | — |
| [FASTA and FAI](fasta.md) | `FastaReader`, `FaiReader` | Record text | — | — | — |
| [BED](bed.md) | `BedReader` | `BedWriter` | — | — | — |
| [GFF3 and GTF](gff3-gtf.md) | `Gff3Reader`, `GtfReader` | Record text | — | — | — |
| [SAM](sam-bam.md) | `SamReader` | `SamWriter` | Native or decoded | — | BGZF only |
| [BAM](sam-bam.md) | `BamReader` | `BamWriter` | Native or decoded | Native | BAI or CSI |

“Record text” means an owned record can format its fields with `write_to()`.
FAI exposes index entries. It does not add random access to a FASTA stream.
Indexed SAM and BAM both require coordinate order and a matching index.

## Inspect a read

Count reads at least 25 bases long. Run this after following the
[checkout instructions](contributing.md#set-up-a-checkout). The sample has three matches.

```mojo
from blazeseq import FastqReader

def main() raises:
    var reader = FastqReader("tests/test_data/fastq_parser/example.fastq")
    var count = 0
    while case .some(row) = reader.next_view():
        if len(row) >= 25:
            count += 1
    print(count)
```

A **view** borrows the reader's storage. Finish using the row and its fields
before advancing. The count survives because it stores only a number.

A checked call such as `next_view()` returns an empty optional at clean EOF
and raises on failure. Ordinary single-reader `views()` and `records()` loops
report read errors to standard error and stop. A count from such a loop
can describe just the valid prefix. Use checked calls when completeness matters.

## Keep selected reads

Suppose the next step needs the matching sequences after the scan. Import
`FastqRecord` and replace the counting loop with this one.

```mojo
var kept = List[FastqRecord]()
while case .some(row) = reader.next_view():
    if len(row) >= 25:
        kept.append(FastqRecord(row))
print(len(kept))
```

Each **record** owns a copy. Memory grows with the number of matches.
If every row needs an owner, use `next_record()`. If only one owner is
needed at a time, allocate `var record = FastqRecord()` once and use
`while reader.read_into(record):`. A successful call replaces its contents.
On SAM and BAM views the corresponding way to retain one row is `row.to_record()`.
An owned alignment can still contain encoded fields.

## Process a group

When a downstream operation accepts multiple reads at once, use a **batch**.
For the same filter, this loop keeps only the current group in use.

```mojo
var count = 0
while case .some(batch) = reader.next_batch(4096):
    for row in batch:
        if len(row) >= 25:
            count += 1
print(count)
```

The batch owns the storage. Its rows borrow from it. Use `batch.get_record(i)`
to keep one FASTQ row independently. A short batch can contain valid records.
Continue until clean EOF. To reuse column allocations, see the
[three access modes](../examples/example_parser.mojo).

For alignments, [native and decoded batches](sam-bam.md#read-alignment-batches)
make a different tradeoff. A retained BAM slice can keep a whole decompression
window alive. Decoding gives repeated access to checked fields.

## Pass a batch to a GPU

A length filter alone rarely justifies moving sequences to a GPU. If the
next step already needs bases on the device, a kernel can check the length
before processing a read. A **device batch** owns device buffers and
`batch.view()` lends them to the kernel.

FASTQ lets you [select columns](fastq.md#choose-a-layout). BAM transfers
[native records and offsets](sam-bam.md#stream-bam-to-the-gpu).
The [GPU guide](gpu.md) walks through a kernel and checks its results.

## Write a filtered stream

If the only purpose of keeping matches is to write them out, pass each
view directly to the writer before advancing. See the [FASTQ filter](fastq.md#write-selected-reads)
and [alignment conversion](sam-bam.md#write-alignments). Alignment writers
also need a header. Opening an output path truncates it. Report success only
after the input reaches EOF and the writer scope exits successfully.

## Check fields and coordinates

A checked read can still defer field validation. For example, reading only
the chromosome of a BED row can miss a malformed score. Call `validate()`
on a tabular or encoded alignment view to check the whole row. FASTQ has
[reader options for ASCII and quality checks](fastq.md#read-and-check-a-file).

`Position` counts bases from one. `Interval` stores zero-based, half-open
boundaries. `Region` owns the reference name and an interval in `bounds`.
For example, `Interval(Position(11), Position(20))` equals `Interval(10, 20)`.

| Input for bases 11 through 20 | Native access | `interval()` |
| --- | --- | --- |
| BED | `chrom_start()` = 10, `chrom_end()` = 20 | [10, 20) |
| GFF3 and GTF | `start()` = 11, `end()` = 20 | [10, 20) |
| SAM POS 11 or BAM offset 10 with 10M | `start()` = 10, `start_position().value().get()` = 11 | [10, 20) when mapped |

## Other delimited data

Use `DelimitedReader("counts.tsv", delimiter=9, has_header=True)` for a
single-byte separator without quoting. `header()` returns the owned header.
Empty fields and trailing separators count toward the row width. Set
`flexible=True` at compile time for varying widths. See the
[in-memory examples](../examples/checked_readers.mojo).

For tests, local API reference generation and benchmarks, see
[Contributing](contributing.md).
