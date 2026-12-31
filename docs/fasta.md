# FASTA and FAI

Use `FastaReader` for sequence data and `FaiReader` for the tabular index
beside a reference. If you only need contig lengths and have a matching
index, reading the FAI avoids scanning the bases.

## Read one sequence at a time

```mojo
from blazeseq import FastaReader, MemoryReader

def main() raises:
    var reader = FastaReader(MemoryReader(">chr1 example\nAC\nGT\n"))
    while case .some(row) = reader.next_view():
        print(row.id(), row.sequence())
        print(row.definition().Id, row.sequence().byte_length())
```

The first line prints `chr1 example ACGT`. The second prints `chr1 4`.
`id()` includes the description. `definition()` separates the first token
from the optional `Description`. Sequence bytes span all lines of the entry.

Use `next_record()` to retain the sequence. Two `FastaRecord` values with
the same sequence compare equal even if their headers differ. Compare
`id()` separately when grouping by reference. To produce wrapped FASTA,
call `record.write(text, line_width=80)` with a mutable `String`. The
default width is 60. A nonpositive width writes an unwrapped sequence.

Paths may contain plain or gzip input. A complete sequence must fit
`max_capacity`. Use `FastaReader[strict=True]` to check identifiers, ASCII
and sequence whitespace, or `check_ascii=True` for just the byte check.
Neither option selects a biological alphabet. Ambiguous bases and protein
symbols can both be valid input.

## Count bases without retaining a contig

The following scan keeps a running length. A chunk can split a line or a
sequence motif. Carry any state your calculation needs across chunks and
reset it at the next header.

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

## Read an index entry

```mojo
from blazeseq import FaiReader, MemoryReader

def main() raises:
    var index = FaiReader(MemoryReader("chr1\t8\t6\t4\t5\n"))
    while case .some(entry) = index.next_view():
        entry.validate()
        print(entry.name(), entry.length(), entry.offset())
        print(entry.line_bases(), entry.line_width())
```

This entry describes `>chr1` followed by a newline and eight bases in two
lines. The first base starts at byte 6. Each full line contains four bases
and occupies five bytes including LF. The fifth base therefore starts at
byte 11. Rewrapping the sequence or changing line endings invalidates these
offsets. A sixth field, when present, gives the quality offset.

Numeric accessors check signed 64-bit bounds. Validation checks the name
and line geometry. Strict mode also rejects whitespace in names and zero
line geometry. It cannot tell whether the index matches a particular file.

Use `index.collect()` to retain all entries or `next_record()` to keep one.
`entry.write_to(text)` on an owned entry emits a tab-separated line.
BlazeSeq reads the metadata but does not seek a FASTA reader to a region.

[All formats](README.md) · [Runnable reader examples](../examples/checked_readers.mojo)
