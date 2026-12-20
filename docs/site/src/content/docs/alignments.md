---
title: Read SAM and BAM
description: Stream alignments with checked reads and choose how long to keep a record.
---

Use `SamReader` for text or gzip-compressed SAM and `BamReader` for BGZF-compressed BAM. Both expose the header before the first alignment. BAM decompression uses zlib one block at a time.

```mojo
from blazeseq import BamReader

def main() raises:
    var reader = BamReader("reads.bam")
    while case .some(row) = reader.next_view():
        if row.flags().is_unmapped():
            continue
        print(row.qname(), row.reference_name(), row.position(), row.sequence_length())
```

Positions are zero-based. Unavailable positions and MAPQ return `None`. Sequence indexing returns ASCII bytes and quality indexing returns numeric Phred scores. Missing sequence and quality fields have length zero. `raw_tags()` exposes the original SAM or BAM auxiliary bytes.

Use the checked loop above to propagate parse failures. The convenience `views()` and `records()` loops report errors and stop. Borrowed rows and their fields expire on advancement. Keep a row with `row.to_record()` or `reader.next_record()`, and call `record.view()` to access its fields. For repeated reads into the same allocation, pass an `AlignmentRecord` to `reader.read_into(record)`.

## References and validation

With an `@SQ` dictionary, every named SAM reference and mate must match a declared `SN`. The reader resolves `=` to the current reference. Unknown names raise a parse error. The reader preserves FLAG bits, including on placed unmapped reads.

Without a dictionary, SAM names are available but their IDs are absent. Pass `require_dictionary=True` to reject named references in that case. Unplaced reads with `*` names remain valid.

Use `row.reference_id()` and `row.mate_reference_id()` for zero-based indices into `reader.header().names` and `lengths`. Owned records retain these indices and the resolved names. The header maps read group and program IDs to positions in `header.lines` through `read_groups` and `programs`.

Checked alignment reads validate auxiliary field boundaries and reject duplicate tags. SAM checks integer and array ranges, decimal floats, character tags and hex bytes. BAM checks binary payload lengths, character tags and hex bytes. A matching BAM CIGAR placeholder with a valid `CG:B,I` array exposes the decoded operations through `cigar()`. The original bytes remain in `raw_tags()`.

## Check completion

Drive `next_view()` or `next_record()` to clean EOF for a complete scan. `has_more()` is a hint and can return false after failure. Ordinary loops report errors to standard error and stop.

After a clean BAM scan, `reader.missing_eof_marker()` reports whether the final empty BGZF member was absent. A missing marker can indicate a file cut between complete blocks. A truncated block or record raises an error during the scan.

## Choose a record lifetime

| Goal | Checked call | Ordinary iteration |
| --- | --- | --- |
| Inspect the current alignment | `reader.next_view()` | `reader.views()` |
| Keep an alignment after advancing | `reader.next_record()` | `reader.records()` |
| Reuse one allocation | `reader.read_into(record)` | Use a `while` loop |

Use `reader.views().enumerate(start=1)` for numbered borrowed rows. Use `enumerate(reader.records())` for numbered owned records. Both loops stop after reporting a parse error.

## Reuse a record

```mojo
from blazeseq import AlignmentRecord, SamReader

def main() raises:
    var reader = SamReader("reads.sam.gz")
    var record = AlignmentRecord()
    while reader.read_into(record):
        var row = record.view()
        print(row.qname(), row.sequence_length())
```

A successful read replaces the previous alignment. At clean EOF, `read_into` returns false. A malformed record raises `ParseError` and stops the reader. Both outcomes preserve the last successful record. Finish using any view of that record before replacing it.

## Input limits

Set `capacity` for the initial buffer, `max_capacity` for the maximum SAM line or BAM record body, and `max_header_bytes` for the header. BAM includes the binary reference dictionary in the header limit. A record can span several BGZF blocks.

Alignment support is sequential and read-only in Mojo. Indexed queries and alignment output are unavailable.
