# SAM and BAM

Use the same flag test for a SAM line and a BAM record. The readers differ
in how they store the fields, when they validate them and whether they can
seek in the input.

| Task | SAM | BAM |
| --- | --- | --- |
| [Read and filter](#read-and-filter) | Plain, gzip or BGZF | BGZF |
| [Keep batches](#read-alignment-batches) | Reusable text storage | Retained windows and slices |
| [Query a region](#indexed-bgzf-sam-and-bam) | Seekable BGZF | Seekable BGZF |
| [Count coverage](#stream-pileup-columns) | Coordinate order | Coordinate order |
| [Write or convert](#write-alignments) | Plain or BGZF | BGZF |
| [Run a GPU kernel](#stream-bam-to-the-gpu) | Convert to BAM first | Native records |

## Read and filter

Only the reader constructor changes for SAM. In the [sample file](../tests/test_data/alignment/reads.sam),
one unmapped row still has a reference and position. Check FLAG before using
a position as evidence that the read mapped.

Use `SamReader` for text or gzip-compressed SAM and `BamReader` for BGZF-compressed BAM. Both expose the header before the first alignment. BAM readers deliver verified BGZF members in file order.

```mojo
from blazeseq import BamReader

def main() raises:
    var reader = BamReader("tests/test_data/alignment/reads.bam")
    while case .some(row) = reader.next_view():
        if row.flags().is_unmapped():
            continue
        print(row.qname(), row.reference_name(), row.start(), row.sequence_length())
```

`start()` and `mate_start()` return zero-based offsets. `start_position()` and `mate_start_position()` return one-based `Position` values corresponding to SAM POS and PNEXT. Unavailable coordinates and MAPQ return `None`. Sequence indexing returns ASCII bytes and quality indexing returns numeric Phred scores. Missing sequence and quality fields have length zero. `raw_tags()` exposes the original SAM or BAM auxiliary bytes.

An encoded BAM read checks the record length and field boundaries through QUAL.
BAM checks names, reference IDs, positions and tags when accessed.
Indexing a quality score or CIGAR operation checks that element. Ordinary
iteration checks the entire field before yielding anything. You can filter on flags, MAPQ and sequence length before paying for
those checks. Copying into a `BamRecord` preserves deferred checks.
To validate every field, call `row.validate()` on each encoded row or read
directly into a `DecodedAlignment`.

## Resolve names and check input

A BAM reference ID is an index into the file's dictionary. To report a
reference length, follow the ID to the header. To find the sample for an
alignment, look up its `RG` tag in the read groups and read the group's
`SM` field. Either lookup can lack a value.

### Inspect the header

Both readers expose the header before the first alignment. Iterate over `reader.header().records()` for text records in input order. Each record yields its fields in storage order. Comments preserve tabs and have no fields.

```mojo
from blazeseq import BamReader

def main() raises:
    var reader = BamReader("reads.bam")
    for record in reader.header().records():
        if case .some(text) = record.comment():
            print(text)
        for field in record:
            print(record.kind(), field.name(), field.value())

    while case .some(row) = reader.next_view():
        if case .some(id) = row.reference_id():
            print(reader.header().reference(id).value().length)
        if case .some(rg) = row.tag("RG"):
            var key = rg.as_string()
            if case .some(group) = reader.header().read_group(key):
                if case .some(sample) = group.get("SM"):
                    print(sample)
```

| Header call | Result when present |
| --- | --- |
| `raw_text()` | Borrowed bytes of the SAM header or the entire BAM `l_text` payload |
| `line_count()` | Number of parsed header records, including comments |
| `line(i)` | Bytes of the zero-based record without its terminator. An invalid index raises. |
| `reference_count()` | Size of the reference dictionary |
| `info()` | File metadata from `@HD`, including version (`VN`) and sort order (`SO`) |
| `version()` | Numeric major and minor components of `VN`, or `None` if there is no `@HD` |
| `is_empty()` | True only if both header text and reference dictionary are empty |
| `references()` | All references in dictionary order, including binary-only entries |
| `records("@RG")` | Read groups in header order |
| `records("@PG")` | Programs in header order |
| `program_roots()` | Programs with no previous program |
| `program_leaves()` | Terminal programs after checking all previous-program links |
| `comments()` | Borrowed comment text in order, preserving tabs, empty comments and duplicates |
| `reference_id(name)` | Zero-based numeric reference ID |
| `reference(id)` | Reference with `id`, `name` and `length`, including binary-only BAM entries |
| `sequence(id)` | Original `@SQ` record with optional metadata such as `M5` and `UR` |
| `read_group(id)` | `@RG` record for a read group |
| `program(id)` | `@PG` record for a program |

Lookups return `None` for missing entries. For example, a BAM binary dictionary can supply a reference even when `sequence(id)` returns `None`. Read a program's `PP` field with `record.get("PP")` and pass its borrowed value directly to `program()` to find the previous program.

Program links can point forward or branch. `program_leaves()` raises for an
unknown `PP` or a cycle. Other header operations remain available. Roots
follow header order. Leaves follow noodles' order, which can differ from
header order when a parent is removed from the candidate list.

For SAM versions before 1.6, repeated keys within a header record resolve
to the last value. Iteration preserves all original fields. Without `@HD`
or from 1.6 onward, duplicate keys raise. Duplicate sequence names,
read group IDs and program IDs across records always raise.

Field names are case-sensitive. `get()` returns borrowed text or `None` for a missing field. Invalid keys raise. A value containing colons or spaces stays intact. The reader checks UTF-8 when you request text. Use `field.value_bytes()`, `record.comment_bytes()` or `header.line(i)` for the original field or line bytes.

`header.raw_text()` preserves mixed LF and CRLF endings, a missing final
newline, non-UTF-8 bytes and BAM NUL padding. It excludes BAM framing and
the binary dictionary. A BAM with only a binary dictionary has empty
`raw_text()` and can still have references. Both readers validate headers
during construction.

The header stores text in one buffer. Records and reference names borrow
slices of it. The dictionaries own their keys and accept borrowed names
through `reference_id()`, `read_group()` and `program()`.

Header views borrow the reader. Finish using them before the next read, or copy text into a `String` to keep it.

### References and validation

With an `@SQ` dictionary, every named SAM reference and mate must match a declared `SN`. The reader resolves `=` to the current reference. Unknown names raise a parse error. The reader preserves FLAG bits, including on placed unmapped reads.

Without a dictionary, SAM names are available but their IDs are absent. Pass `require_dictionary=True` to reject named references in that case. Unplaced reads with `*` names remain valid.

Use `row.reference_id()` and `row.mate_reference_id()` for zero-based IDs for `reader.header().reference(id)`. Owned records retain these indices and the resolved names. The header maps read group and program IDs to zero-based record positions through `read_groups` and `programs`.

On an encoded row, `tags()` and `tag()` check the whole auxiliary section and reject duplicate tags. A malformed tag can raise even when the requested tag appears earlier. Reuse the collection returned by `tags()` for multiple lookups. For repeated passes, retain `row.quality().checked()` or `row.cigar().checked()`. An accessor error leaves the reader usable. A failed decoded read stops the reader and preserves the previous destination.

Full validation checks auxiliary field boundaries and rejects duplicate tags. SAM checks integer and array ranges, decimal floats, character tags and hex bytes. BAM checks binary payload lengths, character tags and hex bytes. A matching BAM CIGAR placeholder with a valid `CG:B,I` array exposes the decoded operations through `cigar()`. The original bytes remain in `raw_tags()`.

### Check completion

Drive `next_view()` or `next_record()` to clean EOF to check framing. Call `validate()` on every row to include fields you skip. `has_more()` is a hint and can return false after failure. Ordinary loops report errors to standard error and stop.

After a clean scan with `BamReader` or `SamReader.open_bgzf`, `reader.missing_eof_marker()` reports whether the final empty BGZF member was absent. A missing marker can indicate a file cut between complete blocks. A truncated block or record raises an error during the scan.

## Choose a record lifetime

Decide first whether the row has to survive the next read. Then decide
whether to decode it. Keeping an encoded record lets you defer work on
fields you may never inspect. Decoding up front checks the entire record
and gives you editable fields.

| Goal | Checked call | Ordinary iteration |
| --- | --- | --- |
| Inspect the current alignment | `reader.next_view()` | `reader.views()` |
| Keep an alignment after advancing | `reader.next_record()` | `reader.records()` |
| Keep decoded fields after advancing | `reader.next_decoded()` | `reader.decoded_records()` |
| Reuse either owner | `reader.read_into(record)` | Use a `while` loop |

Use `enumerate(reader.views(), start=1)` for numbered borrowed rows. Use `enumerate(reader.records())` for numbered owned records. Both loops stop after reporting a parse error.

### Reuse a record

```mojo
from blazeseq import SamReader

def main() raises:
    var reader = SamReader("reads.sam.gz")
    var record = reader.Record()
    while reader.read_into(record):
        print(record.qname(), record.sequence_length())
```

`reader.Record()` creates an unmapped encoded owner with missing fields.
Use the format-specific names from `blazeseq` when you know the input format.

| Reader | Borrowed from `views()` | Owned by the caller |
| --- | --- | --- |
| `SamReader` | `SamView` | `SamRecord` |
| `BamReader` | `BamView` | `BamRecord` |

Both forms provide the same field access. For example, `record.sequence()`
works directly on a `SamRecord` or `BamRecord`. A view expires when its
source advances. A record keeps its bytes until you replace or drop it.

`SamRecord` owns the SAM line and keeps the numbers and field boundaries
parsed by the reader. `BamRecord` owns the binary record body and its
referenced names in one buffer. It keeps field boundaries and reads the
fixed-width fields directly from the body. Both records remain usable after
the reader and its header are gone.

Passing a record to a reader of the other format is a compile-time error.
For a function that works across formats, accept `ref row: A` with
`A: Alignment`. For an explicit borrow of an owned record, use
`var row = record.view()`.

A successful read replaces the previous alignment. At clean EOF, `read_into` returns false. A malformed record raises `ParseError` and stops the reader. Both outcomes preserve the last successful record. Finish using borrowed fields and views before replacing the record.

### Reuse a decoded alignment

Use `DecodedAlignment` when you need repeated access to decoded fields. Both
readers and their indexed queries support the same three operations.

| Operation | Ownership | EOF and errors |
| --- | --- | --- |
| `read_into(row)` | Reuse the owner's allocations | Returns false at EOF and raises on failure. Both preserve the last successful row. |
| `next_decoded()` | New independent owner per call | Returns None at EOF and raises on failure. |
| `decoded_records()` | New independent owner per iteration | Reports errors and stops. |

```mojo
from blazeseq import BamReader, DecodedAlignment

def main() raises:
    var reader = BamReader("reads.bam")
    var row = DecodedAlignment()
    while reader.read_into(row):
        print(row.qname(), row.start(), row.cigar(), row.sequence())
        if case .some(nm) = row.tag("NM"):
            print(nm.as_int())
```

The owner stores the query and resolved reference names, ASCII bases in
stored orientation, numeric Phred scores, CIGAR operations and typed tags.
It remains valid after the reader advances or closes. Both owner types
start unmapped with missing fields when constructed without arguments.

#### Convert an existing alignment

Start with a borrowed view or a retained record. To keep the original encoding,
use the record type for the source format. Either format can be decoded.

| Destination | New independent owner | Reuse existing storage |
| --- | --- | --- |
| SAM | `SamRecord(source)` | `sam.replace(source)` |
| BAM | `BamRecord(source)` | `bam.replace(source)` |
| Decoded | `DecodedAlignment(source)` | `decoded.replace(source)` |

For a scan, pass the desired owner directly to `reader.read_into(row)`.
Encoded owners retain their source format. A decoded owner can be filled
from either reader.
Decoding directly from the reader avoids making an intermediate encoded copy.

Borrowed fields expire when the owner is replaced. `row.cigar()[i]` returns
a standalone operation. `row.tag("XY").value().as_array[DType.int16]()` borrows
a contiguous typed span when XY is a signed 16-bit array. Array indexing
is constant time for decoded SAM and BAM. The owner reuses storage by element
type across rows and retains capacity for the largest fields seen.

A long BAM CIGAR expands into logical operations. The decoded tag list omits
the consumed `CG` field. Use the encoded view or record when you
need physical tags or the original bytes.

### Write a generic alignment consumer

Pass a SAM or BAM view, a retained record or a `DecodedAlignment`
directly to a function constrained by `Alignment`. Use `ref` to borrow
the argument. The same calls expose names, coordinates, flags, bases,
scores, CIGARs and ordered auxiliary fields.

```mojo
from blazeseq import Alignment, BamReader, DecodedAlignment

def report[A: Alignment](ref row: A) raises:
    if case .some(nm) = row.tag("NM"):
        print(row.qname(), row.reference_name(), nm.as_int())

def main() raises:
    var reader = BamReader("reads.bam")
    var decoded = DecodedAlignment()
    while case .some(row) = reader.next_view():
        report(row)
        decoded.replace(row)
        report(decoded)
```

Generic tag code can call `tag.decode_array_into(dst)` with a typed list
such as `List[Int16]`. A type mismatch raises before replacing `dst`.
Use `as_array[dtype]()` on a concrete tag for zero-copy access.

For generic functions that return a borrowed field, supply the origin
of the argument to the associated type, for example
`def bases[A: Alignment, src: ImmOrigin](ref[src] row: A) -> A.Sequence[src]`.
The same applies to `Quality` and `Cigar`. Callers that infer field types
can continue using `row.sequence()`, `row.quality()` and `row.cigar()`.

## Interpret alignment fields

Jump to [CIGAR and coordinates](#work-with-cigars-and-coordinates),
[tags](#read-auxiliary-tags) or [base modifications](#read-base-modifications).

### Choose how to read scores and operations

These examples work with either reader and with retained records. A score
is a numeric Phred byte. A CIGAR operation has a length and a kind.

| Call | What it checks on encoded BAM |
| --- | --- |
| `row.phred(i)` or `row.quality()[i]` | Index, missing marker and selected score |
| `row.cigar()[i]` | Logical operation index and selected opcode |
| `for q in row.quality()` or `for op in row.cigar()` | Entire selected field before entering the loop body |
| `field.checked()` | Entire field once, returning a reusable, printable borrow |
| `field.decode_into(dst)` | Entire field before replacing the destination |
| `field.cursor()` | Individual values as you request them, plus final consistency at exhaustion |

`len(scores)` uses the first BAM byte to identify missing quality. It does
not verify the rest of the missing run. Use `scores.checked()` or finish
the cursor to verify every byte. SAM checks mandatory fields during parsing.
Decoded alignments already contain validated values.

For repeated passes, keep the checked borrow. Use `field.values()` with
`enumerate` or `zip`. Both plain loops and `values()` can raise during
setup. The loop body receives ordinary values.

```mojo
from blazeseq import BamReader

def main() raises:
    var reader = BamReader("reads.bam")
    while case .some(row) = reader.next_view():
        var scores = row.quality().checked()
        for i, q in enumerate(scores.values()):
            if q < 10:
                print(row.qname(), i, q)
        print(scores, row.cigar().checked())
```

For one pass with field-relative errors, use a cursor. Only clean
exhaustion returns `None`. A malformed suffix can follow a valid prefix.
An early `break` leaves the suffix unchecked. For CIGAR, the final call to
`next_op()` compares the total query length with SEQ when both are present.

```mojo
from blazeseq import Alignment

def score_sum[A: Alignment](ref row: A) raises -> Int:
    var scores = row.quality().cursor()
    var total = 0
    try:
        while case .some(q) = scores.next_score():
            total += Int(q)
    except err:
        print(t"Bad quality at index {err.index} value {err.observed}")
        raise err
    return total
```

`next_score()` and `next_op()` raise `AlignmentFieldError`. Match
`err.kind` on `.invalid_score`, `.mixed_missing`, `.invalid_opcode`
or `.query_length`. Indices start at zero. A length mismatch reports
the operation count, observed query length and expected sequence length.
A malformed BAM long-CIGAR tag can raise earlier, when resolving `row.cigar()`.

### Work with CIGARs and coordinates

The first sample alignment starts at SAM position 1 and has CIGAR
`1S2M1I1M`. The soft clip and insertion consume two of the five query
bases without advancing the reference. The three matched positions span
[0, 3) on the reference. Using the read length as the reference span
would overcount by two bases.

Iterate over `row.cigar()` to decode one `CigarOp` at a time. The iterator borrows the alignment, while each operation is a value you can keep. The same calls work on SAM, BAM, retained record views and generic `Alignment` arguments.

```mojo
from blazeseq import BamReader, CigarKind

def main() raises:
    var reader = BamReader("reads.bam")
    while case .some(row) = reader.next_view():
        if case .some(bounds) = row.interval():
            print(bounds.start(), bounds.end(), bounds.length())
            for op in row.cigar():
                if op.kind == CigarKind.SKIP:
                    print(t"Skipped reference bases {op.length}")
```

Use `op.kind.code` for the ASCII symbol. To walk coordinates, advance each cursor by `op.length` when the corresponding predicate returns true.

| Symbol | `CigarKind` | `consumes_query()` | `consumes_reference()` |
| --- | --- | --- | --- |
| M | `MATCH` (match or mismatch) | Yes | Yes |
| I | `INSERTION` | Yes | No |
| D | `DELETION` | No | Yes |
| N | `SKIP` | No | Yes |
| S | `SOFT_CLIP` | Yes | No |
| H | `HARD_CLIP` | No | No |
| P | `PAD` | No | No |
| = | `EQUAL` | Yes | Yes |
| X | `MISMATCH` | Yes | Yes |

On an encoded BAM row, `row.cigar()` resolves a long CIGAR from `CG`
when needed. This can require a scan of the auxiliary section. Once located,
packed CIGAR indexing and `len(ops)` take constant time. Text SAM indexing
walks variable-width operations, so use iteration for sequential access.

`var ops = row.cigar().checked()` computes and saves both spans on BAM.
`ops.query_length()` and `ops.reference_span()` then take constant time.
Calling either method directly on a lazy BAM field scans its operations.
SAM and decoded alignments already store both spans. Use
`row.sequence_length()` for bases actually stored in SEQ.

Both end coordinates are zero-based and exclusive. For example, SAM POS 11 with `2S3M4N2M` starts at 10, consumes 7 query bases, spans 9 reference bases and ends at 19.

| Condition | Exact end from `interval()` | `overlap_end()` |
| --- | --- | --- |
| No position | `None` | `None` |
| Positioned but unmapped or missing CIGAR | `None` | start + 1 |
| Mapped with a CIGAR consuming zero reference bases | start | start + 1 |
| Mapped with positive reference span | start + span | start + span |

`interval()` returns the exact half-open reference span. `to_region()` pairs it with an owned reference name when both are available. An insertion-only alignment can have an empty interval and no final base (`bounds.end_position()` returns `None`) even when POS is present.

`overlap_interval()`, `overlap_end()` and `intersects(region)` use the index convention of at least one base for positioned records. Check `row.flags().is_unmapped()` separately when filtering for mapped reads.

#### Project between query and reference

Query offsets index the stored SEQ, including soft clips. Reverse reads use
the same increasing offsets. Projection follows the logical CIGAR even when
SEQ is missing. Unmapped records and records without POS or CIGAR produce
no pairs or blocks. Coordinates outside the corresponding span return `None`.

```mojo
from blazeseq import MemoryReader, SamReader


def main() raises:
    var reader = SamReader(
        MemoryReader("q\t16\tr\t11\t60\t2S3M4N2M\t*\t0\t0\tACGTTAA\t*")
    )
    var row = reader.next_view().value()
    print(row.project_reference(10).value().query.value())      # 2
    print(row.project_query(5).value().reference.value())   # 17
    print(row.project_reference(13).value().kind)  # N
    for block in row.aligned_blocks():
        print(block.query_start, block.reference_start, block.length)
```

| Operation | Query offset | Reference position |
| --- | --- | --- |
| `M`, `=`, `X` | Present | Present |
| `I`, `S` | Present | Absent |
| `D`, `N` | Absent | Present |
| `H`, `P` | No pair | No pair |

Use `project_reference()`
or `project_query()` to distinguish a gap from an out-of-range lookup.
Each returns an optional `AlignedPair` with `query`, `reference` and `kind`.

Point lookups start at the first operation. For a full traversal use
`aligned_pairs()` for aligned bases or `aligned_pairs(include_gaps=True)`
to include one-sided steps. `aligned_blocks()` returns one `AlignedBlock`
per nonempty `M`, `=` or `X` run, preserving operation boundaries. Both
iterators borrow the CIGAR and yield independent values. The default pair
iterator skips an entire intron in one step.

### Read auxiliary tags

Use `row.tag("NM")` for a single lookup. Names are case-sensitive. A missing tag returns `None`. Invalid names and mismatched accessors raise errors. The same calls work on a BAM row and on either retained record type.

```mojo
from blazeseq import SamReader

def main() raises:
    var reader = SamReader("reads.sam")
    while case .some(row) = reader.next_view():
        if case .some(nm) = row.tag("NM"):
            print(nm.as_int())
        if case .some(xy) = row.tag("XY"):
            var values = xy.as_array[DType.int16]()
            for value in values:
                print(value)
```

Lookup scans from the first tag. For several fields, use `for tag in row.tags()` to visit them once in storage order. Inspect `tag.name()` and `tag.kind()` to identify the name and native type. For example, samtools may encode SAM `NM:i:1` as BAM type `C`. Both support `as_int()`.

| Type | Accessor | Result |
| --- | --- | --- |
| `i` and BAM `c C s S I` | `as_int()` | `Int` including unsigned values through 4294967295 |
| `f` and BAM `d` | `as_float()` | `Float64` with single precision for `f` |
| `A` | `as_char()` | ASCII byte |
| `Z` | `as_string()` | Borrowed UTF-8 text |
| `H` | `as_hex()` | Borrowed hex digits |
| `B` | `as_array[dtype]()` | Borrowed array with the exact element type |

For arrays, `tag.subtype()` returns `c`, `C`, `s`, `S`, `i`, `I`, or `f`. These map to `DType.int8`, `uint8`, `int16`, `uint16`, `int32`, `uint32`, and `float32` respectively.

Both readers borrow the original bytes. BAM supports constant-time length and indexing, including unaligned data. Opening a SAM array counts delimiters once for `len(values)`. Each indexed read scans from the beginning, so use a loop for linear traversal. Negative and past-end indices raise. Empty arrays have length zero.

`tag.raw_value()` includes the array subtype and framing. `values.raw_bytes()` returns only the comma-separated SAM elements or little-endian BAM payload. Finish using tags, text and arrays before advancing the reader or replacing the owning record. A physical BAM `CG` tag remains accessible even when it supplies the logical CIGAR.

### Read base modifications

Call `row.base_modifications()` on a borrowed view, retained record or
decoded alignment. It reads `MM` first and uses legacy `Mm` only if `MM`
is absent. If both are missing, it returns `None`. An empty `MM:Z:` returns
an empty list. Invalid groups and positions raise even if a valid `Mm` follows.
The returned groups own their data and survive reader advancement.

```mojo
from blazeseq import SamReader, MemoryReader

def main() raises:
    var reader = SamReader(MemoryReader(
        "r\t20\t*\t0\t0\t*\t*\t0\t0\tACGGGT\t*\tMM:Z:C+mh?,0,1;\n"
    ))
    while case .some(row) = reader.next_view():
        if case .some(groups) = row.base_modifications():
            for group in groups:
                match group.codes:
                    case .letters(ref letters):
                        print(letters.text(), group.positions)
                    case .chebi(id):
                        print(id, group.positions)
```

This prints `mh [4, 2]`. The reverse flag makes the parser count from
the end of the stored sequence. Positions are zero-based indices into
`row.sequence()` in the order reported by the tag.

The parser borrows the tag bytes, decodes groups one at a time internally
and returns the complete list. An error in any group fails the call.

| `BaseModificationGroup` field | Meaning |
| --- | --- |
| `base` | `FundamentalBase` preserves the MM letter, including `.U` and `.N`. |
| `strand` | `ModificationStrand.plus` or `.minus` relative to the original read. The sign does not change scan order. |
| `status` | `ModificationStatus.omitted` and `.implicit` (dot) indicate low probability at skipped bases. `.unknown` (question mark) leaves their status unspecified. |
| `codes` | `ModificationCodes.letters` contains nonempty, ordered ASCII letters. `.chebi` contains one `UInt32` identifier. |
| `positions` | Owned `List[Int]` of stored sequence indices. An empty list is valid. |

Use `strand` in place of `reverse_strand` and match `codes` in place of the
former string and optional `chebi_id` pair. Construct letter codes with
`ModificationCodes("mh")` and numeric codes with `ModificationCodes.chebi(76792)`.

Sequence matching ignores case and treats U and T as equivalent. N counts
every position. Modification letters retain their original case and order,
including duplicates. Deltas allow leading zeros and reject signs.
Missing SEQ permits groups without positions.

Catch `ModificationError` directly around `base_modifications()` to inspect
`kind`, `group_index` and `byte_offset`. Both indices start at zero. The
offset starts after `MM:Z:`. An invalid position points to the first digit
of its delta, overflow points to the offending digit and unexpected EOF
points to the value length. Tag-level failures have no group or offset.

When `MM` or `Mm` is present, `base_modifications()` checks optional `MN`
before parsing groups. A negative or non-integer value raises `.invalid_mn`.
A length different from the stored SEQ length raises
`.sequence_length_mismatch`, which can indicate stale calls after hard
clipping. If SEQ is missing, only the length comparison is skipped.

Read `ML` (legacy `Ml`) separately. Generic `row.tag()` lookups
are case-sensitive and use the exact spelling requested.

#### Parse an MM value without a record

Pass the value without the `MM:Z:` prefix and the sequence in stored order.
The `reverse=` keyword is required. Set it to `True` when the stored sequence
is reverse complemented, regardless of the strand signs in the tag.

```mojo
from blazeseq import parse_base_modifications

def main() raises:
    var groups = parse_base_modifications("C+mh?,0,1;", "ACGGGT", reverse=True)
    print(groups[0].positions)
```

This prints `[4, 2]`. The result is an owned `List[BaseModificationGroup]`.
An empty MM value returns an empty list. Invalid MM values raise the same
`ModificationError` as `row.base_modifications()`.

For a `StringSpan` or `Span[Byte]`, the parser checks the entire sequence
for ASCII letters, `=` or `.` before parsing MM. Invalid input raises
`.invalid_sequence` without an MM location. An empty sequence or a lone
`*` means missing SEQ. Requesting positions then raises `.missing_sequence`.

With an existing alignment, use
`parse_base_modifications(mm, row.sequence(), reverse=row.flags().is_reverse())`.
The `AlignmentBases` trait lets generic `Alignment` code pass validated
bases directly. Packed BAM bases stay lazy. Quality fields are rejected
at compile time.

### Print records and fields

Use lowercase accessors such as `row.cigar()` to print field values.
`print(row)`, `String(row)` and `repr(row)` use the same SAM-style text for
borrowed, retained and decoded alignments. Only `print` adds a newline.

```mojo
from blazeseq import BamReader

def main() raises:
    var reader = BamReader("reads.bam")
    print(reader.header())
    while case .some(row) = reader.next_view():
        print(row)
        print(row.flags(), row.cigar(), row.sequence(), row.quality())
        for tag in row.tags():
            print(tag)
```

Rows display one-based positions, Phred+33 qualities and integer tags as
`i` regardless of BAM storage width. Missing CIGAR, sequence and quality
display as `*` in a row and as empty text on their own. Headers display
parsed lines without trailing padding.

Formatting is for inspection. It can normalize spelling and shows diagnostics
such as `<invalid alignment: …>` for deferred errors. Call `row.validate()`
on encoded rows when errors should propagate.

## Read alignment batches

When passing work to another stage, bound the number of batches waiting
for a consumer. A small retained slice can hold a full decode window.
If only a few reads survive a filter, copy those rows and release the batch.

Use `batches()` for retainable native rows or `decoded_batches()` for
a fully checked `DecodedAlignmentBatch`. Both methods also work on indexed
queries. Indexing and iteration borrow rows. Call `batch[i].to_record()` to
keep one independent row after the batch is released or refilled.

| Batch | Borrowed row | Independent row | Storage |
|---|---|---|---|
| `SamBatch` | `SamView` | `SamRecord` | Text, offsets and parsed field ranges |
| `BamBatch` | `BamView` | `BamRecord` | Retained range of a decompressed BAM window |
| `DecodedAlignmentBatch` | `DecodedAlignmentView` | `DecodedAlignment` | Groups of pooled names, bases, scores, CIGARs and tags |

```mojo
from blazeseq import SamReader, SamWriter

def rewrite_sam(src: String, dst: String) raises:
    var stream = SamReader(src).batches(max_records=4096)
    with SamWriter(dst, stream.header()) as writer:
        while case .some(var batch) = stream.next_batch():
            writer.write_raw(batch)
```

A named reader moves into the stream with `reader^.batches()`. The positive
`max_records` limit defaults to 4,096. A batch can be shorter. Sequential
SAM and indexed cursors also stop after about 8 MiB of source record
data, keeping the final row intact. Decoded fields can occupy more memory.
Use `next_batch()` for checked traversal. A valid prefix can be delivered
before a later parse error is reported on the next call.

`SamBatch.copy_encoded_into(data, offsets)` takes writable spans sized for
`batch.encoded_size()` bytes and `len(batch) + 1` Int64 offsets. Each
half-open interval includes exactly one trailing LF, including for CRLF
input and a final line without a newline. Headers stay separate. Raw SAM
batch output validates the fields in order. Use `writer.write(batch)` with
any of the three host batches to serialize logical records in order, including
SAM to BAM and BAM to SAM conversion. A failure leaves earlier writes intact.

### Reuse SAM and decoded storage

```mojo
from blazeseq import SamReader, SamBatch, DecodedAlignmentBatch

def read_sam(src: String) raises:
    var stream = SamReader(src).batches()
    var batch = SamBatch()
    var decoded = DecodedAlignmentBatch()
    while stream.read_into(batch):
        batch.decode_into(decoded)
        for row in decoded:
            print(row.qname())
```

`read_into(batch)` on a native SAM traversal replaces the contents using the
existing allocations. EOF returns false. EOF and an error before the first
row preserve the destination. After a successful partial batch, the next
read reports any pending error. Use `batch.clear()` to discard SAM rows.

Both native batch types offer `decode()` for a new independent batch and
`decode_into(dst)` for reuse. If validation fails, `dst` contains the valid
prefix. If all rows need decoding, prefer `decoded_batches()` directly so
the BAM reader can schedule decoding on its workers.

`DecodedAlignmentBatch.append(row)` copies a decoded view or an edited
`DecodedAlignment` after validating the edit. `clear()` retains the first
field pool for reuse and releases additional groups.

### Keep a BAM range

`batch.slice(start, count)` retains a zero-based range without copying
record bytes. For example, `batch.slice(0, min(10, len(batch)))` keeps up
to ten rows. A slice can outlive the reader and its parent batch. Even one
row keeps the entire backing window alive. The cache holds only idle windows.
Reading continues by allocating new storage when all windows are retained.
Limit outstanding batches or use `to_record()` for sparse long-lived results.

## Stream pileup columns

A pileup groups alignments by reference position. Decide what counts as
coverage before summing entries. A deletion spans a reference position
without supplying a base there.

Use a coordinate-sorted input with a reference dictionary. Move the reader
into the pileup with `reader^.pileup()`. The pileup reads ahead by one
mapped record with a positive reference span. Each active alignment retains
its encoded record and logical CIGAR. Storage is reused as records expire.

```mojo
from blazeseq import MemoryReader, SamReader


def main() raises:
    var reader = SamReader(
        MemoryReader(
            "@SQ\tSN:r\tLN:100\n"
            "a\t0\tr\t1\t60\t1M1D1M\t*\t0\t0\tAG\tII\n"
            "b\t0\tr\t2\t60\t2M\t*\t0\t0\tCT\tII\n"
        )
    )
    var pileup = reader^.pileup()
    while case .some(column) = pileup.next_column():
        var bases = 0
        for entry in column:
            if entry.base():
                bases += 1
        print(column.reference_id, column.position, len(column), bases)
```

Columns use zero-based reference positions. `len(column)` includes deletions
and skips. The example prints two entries and one available base at position 1.
Entries with the same position retain file order. Finish using a column,
its entries and borrowed records before calling `next_column()` again.
Clean EOF returns `None`. Read errors, missing mapped coordinates and sort
violations raise and terminate the stream.

| Entry operation | Result |
| --- | --- |
| `record()` | Borrowed `SamRecord` or `BamRecord` including flags and tags |
| `kind()`, `is_deletion()`, `is_refskip()` | Distinct `D` and `N` operations |
| `query_position()` | Stored offset, absent for `D` and `N` |
| `base()`, `quality()` | Optional ASCII byte and numeric Phred score |
| `is_head()`, `is_tail()` | First and last reference positions of the original alignment |
| `indel()` | Following insertion length, negative deletion length, or zero |
| `insertion_start()` | First stored offset of the following insertion, if present |

Only covered positions are emitted. Insertions have no column of their own.
A leading insertion has no preceding anchor and is available through
`aligned_pairs(include_gaps=True)`. Unmapped and zero-reference-span reads
contribute no columns. The stream applies no depth cap, duplicate removal,
mate overlap correction, quality threshold or BAQ adjustment.

For indexed input, call `var hits = reader.query(index, region)` followed by
`var pileup = hits^.pileup()`. This consumes the query cursor. Output is
clipped to the requested half-open interval. `query_many()` and `execute()`
use the normalized interval union, avoiding duplicate columns or traversal
of gaps between windows.

## Indexed BGZF SAM and BAM

Use a sequential scan to process the whole file. For repeated lookups on
a coordinate-sorted file, build the index once and reuse it. If two requested
regions overlap, [plan a union](#reuse-a-query-plan) to avoid reporting the
same alignment twice. Use [virtual offsets](#save-and-restore-alignment-positions)
to return to a known record without a region query.

### Build or load an index

BGZF SAM and BAM share `Index`, `IndexBuilder` and zero-based, half-open
`Region` intervals. Plain SAM and ordinary gzip streams support sequential
reading only.

`Index.build(path)` opens its own BGZF reader, detects BAM by its decompressed
signature and scans the alignments once. The result lives in memory.
`Index.build(reader)` consumes an existing BGZF reader through EOF and requires
it to be positioned at the first alignment. A seekable reader can query the
index immediately after construction.

```mojo
from blazeseq import Index, Region, SamReader

def main() raises:
    var reader = SamReader.open_bgzf("sample.sam.bgz")
    var index = Index.build(reader)
    var hits = reader.query(index, Region("chr1", 0, 5))
    while case .some(row) = hits.next_view():
        print(row.qname())
```

Both build methods and `IndexBuilder(header)` accept the same `format` keyword.
`index.format()` reports the resolved `IndexFormat`.

| Selection | Behavior |
| --- | --- |
| `.auto` (default) | Use BAI if every declared reference is at most 536,870,912 bases, otherwise use CSI for the whole file. |
| `.bai` | Reject longer references before scanning records. |
| `.csi` | Use a minimum shift of 14 and choose the depth from the longest reference. |

To load a raw or BGZF-wrapped sidecar, use `Index("sample.bam.bai")`.
`Index.discover(path)` checks for an adjacent `.csi` first and then `.bai`.
Discovery follows this order independently of the build default.

```mojo
from blazeseq import Index, BamReader, Region

def main() raises:
    var index = Index.build("sample.bam", format=.csi)
    var reader = BamReader("sample.bam")
    var hits = reader.query(index, Region("chr1", 0, 5))
    while case .some(row) = hits.next_view():
        print(row.qname())
```

Construction requires `@HD SO:coordinate` and checks dictionary order and
nondecreasing positions. Ties are allowed. A row with only one of reference
ID and position raises an error. Unplaced unmapped reads must form a final
tail. SAM requires a dictionary entry for every named reference.

Use `index.metadata(id)` for the first and exclusive last virtual offsets
and mapped and unmapped counts. Placed unmapped records count toward their
reference. An empty reference in a newly built index has no metadata.
`index.unplaced_count()` counts the tail.

### Build while reading

Use `IndexBuilder` when processing the same records during construction.
This also works on a forward-only BGZF source. Query execution requires seeking.

```mojo
from blazeseq import IndexBuilder, BamReader

def main() raises:
    var reader = BamReader("sample.bam")
    var builder = IndexBuilder(reader.header())
    var start = reader.tell()
    while case .some(row) = reader.next_view():
        var end = reader.tell()
        builder.add(row, start, end)
        print(row.qname())
        start = end
    var index = builder^.finish()
    print(index.unplaced_count())
```

Start at the first alignment and add every row, including unmapped reads.
Each virtual range must be nonempty and begin where the previous one ended.
An error from `add()` invalidates the builder. Call `finish()` only after a
checked read reaches clean EOF. The builder cannot detect a missing prefix
or suffix or a read failure outside `add()`.

### Reuse a query plan

`reader.query(index, region)` and `reader.query_many(index, regions)` own their
plans. The index borrow ends after planning. For repeated execution, build an
`AlignmentQueryPlan` once. Each cursor borrows its plan and its own reader.

```mojo
from blazeseq import Index, BamReader, Region

def main() raises:
    var reader = BamReader("sample.bam")
    var index = Index.discover("sample.bam")
    var regions: List[Region] = [
        Region("chr1", 0, 5),
        Region("chr1", 3, 10),
    ]
    var plan = index.plan(reader.header(), regions)
    print(plan.interval_count(), plan.chunk_count())
    var hits = reader.execute(plan)
    while case .some(hit) = hits.next_view():
        print(hit.qname())
```

Use each index and plan only with the exact input it describes. In-memory
indexes retain the SAM or BAM encoding. Queries check reference counts
and reject known encoding mismatches at runtime. Sidecars do not identify
the original encoding or file.
The plan owns resolved intervals and candidate virtual ranges, so the header
and index used to build it can be released. Execution filters candidate records
for exact overlaps. Reusing the plan on a second reader repeats the full query.

Intervals are zero-based and half-open. Empty intervals return no hits. Reversed intervals, negative starts and unknown references raise. Overlap includes deletions and reference skips. A placed unmapped alignment or zero-span alignment occupies one base. Multiple intervals return the union in file order, preserving distinct records with identical names.

A query borrows and repositions its reader. It supports the same checked
reads and owner types as a sequential reader. Use `hits.views()` for borrowed
rows, `hits.records()` for encoded owners or `hits.decoded_records()` for
decoded owners. Use `hits.read_into(record)` to reuse either owner. A loop reports a diagnostic and stops on a read error. Save a `VirtualOffset` with `tell()` before querying to resume at the same record with `seek()`. After seeking, diagnostic record numbers and decoded byte counts restart at the new position.

Use `reader.query_unmapped(index)` for the unplaced tail (samtools region `*`). To include placed reads with flag 0x4, use `reader.query_unmapped(index, include_placed=True)`, which scans the entire file.

For reusable unmapped queries, pass `index.plan_unmapped()` or
`index.plan_unmapped(include_placed=True)` to `execute()` via a named plan.
Use `index.write(path)` to save a standalone BAI or CSI sidecar.

### Batch indexed results

Move a query into `batches()` after planning. This works for a single
region, a union of intervals, an unmapped query or a reusable plan.
The batch stream keeps the query's reader and plan borrows. Returned
batches can outlive that stream. Query results keep file order and the
same overlap and duplicate rules as record-by-record traversal.

```mojo
from blazeseq import BamReader, Index, Region

def count_hits(path: String) raises -> Int:
    var reader = BamReader(path)
    var idx = Index.discover(path)
    var hits = reader.query(idx, Region("chr1", 0, 1000))
    var batches = hits^.decoded_batches(max_records=256)
    var count = 0
    while case .some(var batch) = batches.next_batch():
        count += len(batch)
    return count
```

For indexed SAM, open the reader with `SamReader.open_bgzf(path)`.
Use `backend()` and `workers()` on that reader to inspect the decoder.
Indexed batching collects hits from the existing record cursor. It does
not parallelize the query.

### Save and restore alignment positions

Use `SamReader.open_bgzf(path)` for BGZF SAM when you need virtual offsets.
The usual `SamReader(path)` reads plain or gzipped text sequentially.
`BamReader(path)` opens BGZF by default.

```mojo
from blazeseq import SamReader

def main() raises:
    var reader = SamReader.open_bgzf("reads.sam.bgz", workers=2)
    var start = reader.tell()
    if case .some(row) = reader.next_view():
        print(row.qname())
    reader.seek(start)
```

Save a position before reading a record and reuse it only on the same input.
Seeking invalidates borrowed rows and restarts diagnostic counts. A BGZF reader
can report a `VirtualOffset` even on a forward-only stream. Seeking and BAM
queries require a seekable byte source. A file descriptor backed by a pipe can
still fail at runtime.

`Tellable` defines `Position` and `tell()`. `Seekable` adds `seek(position)`.
`MemoryReader` and `FileReader` use `Int` byte offsets. The alignment readers
account for buffered data when reporting BGZF positions.

## Write alignments

Pass the output header when opening a writer. This example converts BAM to SAM and keeps mapped rows.

```mojo
from blazeseq import BamReader, open_writer

def main() raises:
    var reader = BamReader("reads.bam")
    with open_writer("mapped.sam", reader.header()) as writer:
        while case .some(row) = reader.next_view():
            if not row.flags().is_unmapped():
                writer.write(row)
```

The scope owns a snapshot of the header. It emits the header once, even for an empty stream. Opening a path truncates it. Check for success after scope exit, when the final bytes and any index have been written.

| Destination | Encoder |
| --- | --- |
| `.sam` | Plain SAM |
| `.sam.gz`, `.sam.bgz` | BGZF SAM |
| `.bam` | BGZF BAM |

With a header, `open_writer` rejects other suffixes before opening the file. Use `SamWriter(destination, header)` or `BamWriter(destination, header)` for other filenames, borrowed file handles and mutable `List[Byte]` buffers. The writer leaves borrowed handles open and appends to memory. Explicit SAM paths ending in `.gz` or `.bgz` select BGZF. Pass `bgzf=True` to compress SAM on a borrowed handle or list. Existing headerless FASTQ output still uses gzip for `.gz`.

BGZF writing requires libdeflate. The default level is 6, with levels 0 through 12 supported. The default `workers=1` runs serially. Values up to 64 include the caller in the budget. Parallel compression keeps a bounded set of blocks in flight and emits them in order. `flush()` drains the buffers. Successful close adds the BGZF EOF block.

### Choose a record path

- `write(row)` serializes any SAM or BAM view, encoded owner, decoded alignment or decoded batch view. It checks deferred fields and destination limits. For example, BAM stores a 4-bit alphabet and normalizes lowercase bases. A SAM base with no BAM code raises an error.
- `write_raw(row)` accepts an encoded view or owner of the matching format. It completes deferred validation and preserves SAM field bytes or the BAM record body. It emits one LF for SAM and rebuilds BAM block framing. Header serialization and BGZF block boundaries are independent of this choice.
- Validation and encoding errors emit no part of the offending record. Catch the error inside the scope to skip that record. I/O and compression failures stop further output. An exception in the loop can still leave a readable file containing the accepted prefix.

**Keep dictionaries compatible.** SAM names resolve against the output header. BAM and decoded rows with numeric IDs retain them, including mate IDs. The writer checks bounds. Reordering the dictionary can silently change which reference a valid ID denotes. Update the record IDs yourself before writing.

### Construct and edit records

```mojo
from blazeseq import AlignmentHeader, DecodedAlignment, Position, SamWriter

def main() raises:
    var h = AlignmentHeader.parse("@HD\tVN:1.6\n")
    h.add_reference("r", 100)
    h.add_read_group("group1", sample="sample1")
    h.add_program("filter", version="1")
    h.add_comment("Example output")
    var row = DecodedAlignment()
    row.set_qname("read1")
    row.set_flags(0)
    row.set_reference(h, "r")
    row.set_position(Position(1))
    row.set_mapping_quality(60)
    row.set_sequence("ACGT")
    row.set_quality([30, 31, 32, 33])
    row.set_cigar("4M")
    row.set_tag("RG", "group1")
    row.set_tag_field("AB:B:i,-1,7")
    row.validate()
    with SamWriter("reads.sam", h) as writer:
        writer.write(row)
```

Start with `AlignmentHeader()`, parse SAM text, or call `reader.header().copy()`. Use `set_version`, `set_reference_field(name, key, value)` and `remove_reference(name)`. Use `set_field(line_index, key, value)` for arbitrary fields, including read groups and programs. Empty values remove a field. `add_line`, `replace_line` and `remove_line` handle complete records. Line indexes start at zero. Each edit rebuilds and checks the dictionary before replacing the old header. For large headers, prefer parsing the text once. Output groups HD, SQ, RG, PG and CO records in that order and includes binary-only references as SQ lines.

Construct `DecodedAlignment(view)` to edit an existing row. Reference and mate setters accept a header and either a name or a zero-based ID. Use `clear_reference()` or `clear_mate_reference()` for missing references and `set_position(None)` for a missing position. Setters check individual values immediately. You can change the sequence before its scores and CIGAR. Both `validate()` and `write()` check lengths. Update or remove derived tags such as NM and MD yourself. `set_tag` accepts integers, Float32, strings and typed lists. `remove_tag` removes one key.

### Write BAI and CSI indexes

```mojo
from blazeseq import BamReader, BamWriter, Index

def main() raises:
    var reader = BamReader("sorted.bam")
    with BamWriter(
        "copy.bam", reader.header(), workers=4, index=True, index_format=.csi
    ) as writer:
        while case .some(row) = reader.next_view():
            writer.write_raw(row)

    var index = Index.build("sorted.bam", format=.csi)
    index.write("sorted.bam.csi")
```

Path-based BAM and BGZF SAM output support `index=True`. For example, use `SamWriter("sorted.sam.bgz", header, index=True, index_format=.csi)`. Both `.sam.gz` and `.sam.bgz` select BGZF through `open_writer`. Plain SAM rejects indexing before opening the destination. The default is disabled. Choose `index_format=.auto`, `.bai` or `.csi`. Automatic selection uses CSI when a declared reference exceeds 2²⁹ bases. Forced BAI rejects such a header. Indexing requires `SO:coordinate`, ordered positions within each reference and all unplaced rows at the end. An out-of-order row is rejected before output. A standalone index uses its resolved format regardless of the path you supply to `Index.write`.

**Manage old indexes when replacing files.** Only the requested sidecar is written. An older adjacent CSI takes precedence over a new BAI in `Index.discover()`. If finalization fails, verify both files before using them.

## Process native BAM on a GPU

The [GPU guide](gpu.md) introduces launches and synchronization. BAM kernels
receive encoded records. They can inspect flags without expanding bases or
building a decoded batch.

A compressed block can end in the middle of a record. The GPU receives whole records.

| Boundary | Contents | May split a record? |
|---|---|---|
| BGZF member | Compressed bytes, compressed start, decoded length and integrity status | Yes |
| Decode window | Ordered decoded bytes, with carry into the next window | Yes |
| Record batch | Whole length-prefixed records and relative byte offsets | No |

The contiguous transport layout for N records uses a byte buffer and N + 1 signed 64-bit offsets. Offset zero is 0, the sentinel is the used byte count, and each half-open interval includes its four-byte little-endian length. A header and BGZF framing never appear in these buffers. Reference IDs are relative to the original dictionary. Carry that dictionary once per stream. Changing dictionary order requires an explicit application remap.

### Move encoded BAM batches

Use `writer.write_raw(batch)` to pass a `BamBatch` straight through. To supply your own memory, allocate `batch.encoded_size()` bytes and `len(batch) + 1` Int64 offsets, then call `batch.copy_encoded_into(Span(data), Span(offsets))`. The first offset is zero. Each interval contains one complete BAM record including its length word. Pass only the used spans to `BamBatchView`.

For a GPU application the same buffers can live in pinned memory. This example shows a synchronized round trip. It retains the header on the host.

```mojo
from blazeseq import BamReader, BamWriter
from max.gpu.host import DeviceContext

def copy_bam(src: String, dst: String) raises:
    var stream = BamReader(src).batches()
    with DeviceContext() as ctx:
        with BamWriter(dst, stream.header()) as writer:
            while case .some(var batch) = stream.next_batch():
                var device = batch.to_device(ctx)
                # Application kernels can use device.data and device.offsets.
                var result = device.copy_to_host(ctx)
                writer.write_raw(result.view())
```

Use `StagedBamBatch(batch, ctx)` to manage pinned storage explicitly. Staging preserves deferred validation. A host view checks framing and borrows its buffers. Keep the storage unchanged until the view expires. Call `view.row(i, header)` for a borrowed record or `view.encoded_record(i)` for its framed bytes. The writer validates each row in the supplied order. Previously accepted rows remain written if a later record fails.

### Stream BAM to the GPU

Use `device_batches(ctx)` for sequential uploads. It consumes the BAM reader like `batches()`. Use `reader^.device_batches(ctx)` for a named reader. The runtime argument `gpu_framing` defaults to `False`. Both modes decompress BGZF on the CPU and defer field content checks. Complete records from several input windows can share one upload.

Set `gpu_framing=True` to build record offsets on the GPU. For seekable BAM files with libdeflate and at least 1 MiB of free input space, the reader can inflate complete BGZF members directly into pinned memory. It drains any header read-ahead, reuses the worker pool and uploads verified ranges in order while later members decompress. Other sources, zlib and small windows retain buffered input. The device checks proposed boundaries against the chain of BAM record lengths and repairs failed segments locally. The reader waits for the record count and complete byte extent before returning each batch. This synchronizes earlier work on the same stream. A record split across windows may be uploaded again. Batch boundaries can differ between modes.

```mojo
from blazeseq import BamReader
from max.gpu.host import DeviceContext

def upload(path: String, gpu_framing: Bool = False) raises -> Int:
    with DeviceContext() as ctx:
        var stream = BamReader(path, workers=8).device_batches(
            ctx, pinned_bytes=32 * 1024 * 1024, max_records=65536,
            gpu_framing=gpu_framing,
        )
        var pending = stream.next_batch()
        var count = 0
        if pending:
            var dst = pending.take()
            while True:
                # Enqueue application work on ctx before reusing dst.
                count += dst.num_records
                if not stream.read_into(dst):
                    break
        ctx.synchronize()
        return count
```

- `next_batch()` returns an independent `DeviceBamBatch` with exact lengths, or `None` at EOF. Retained batches consume caller-owned device memory.
- `read_into(dst)` reuses or grows device buffers. Use the first `dst.num_bytes` bytes and `dst.num_records + 1` offsets. The rest of each allocation may contain stale values. EOF and input errors preserve the last successful batch. With GPU framing enabled, a reusable destination alternates two device buffer pairs so incomplete input cannot overwrite published rows. This costs up to one additional pair per reused destination. Always read the current buffer handles after success. Discard the destination if a device transfer itself fails.
- Enqueue consumers on the same context stream. Coordinate any other stream explicitly before using or overwriting its buffers. With CPU framing the reader waits on a slot's upload event before refilling it. Synchronize at the end to observe asynchronous errors.
- The total pinned budget covers two slots and host metadata. CPU decode buffers, a pending reader batch and device allocations are separate. If one record cannot fit, call `stream.increase_pinned_limit(larger_total)` and retry on the same stream. CPU framing needs the encoded length plus 16 bytes per slot. GPU framing reserves 24 bytes total for status and divides the remainder between the two data slots. Each slot must fit a complete record. Reader record-size limits still apply.
- Use `stream.header()` for the dictionary. After successful exhaustion, `stream.missing_eof_marker()` reports missing BGZF termination. Use explicit reads for error handling. Iteration reports an error to stderr and stops.

### Read BAM fields inside a kernel

Pass `batch.data`, `batch.offsets`, `Int64(batch.num_bytes)` and
`Int64(batch.num_records)` to the kernel with a result buffer sized for the
active rows. This example writes the stored sequence length and reserves
-1 for an invalid record layout.

```mojo
from blazeseq import DeviceBamBatchView
from max.gpu import global_idx

def lengths(
    data: ImmPointer[Byte, ImmUntrackedOrigin],
    offsets: ImmPointer[Int64, ImmUntrackedOrigin],
    size: Int64,
    count: Int64,
    output: MutPointer[Int64, MutUntrackedOrigin],
):
    var i = global_idx.x
    if i < Int(count):
        var rows = DeviceBamBatchView(
            Span(unsafe_ptr=data, length=Int(size)),
            Span(unsafe_ptr=offsets, length=Int(count) + 1),
        )
        guard case .some(row) = rows.row(i) else:
            output[unsafe_offset=i] = -1
            return
        output[unsafe_offset=i] = Int64(len(row.sequence()))
```

All views borrow the batch. Keep it unchanged until the kernel finishes.
`row(i)` checks the selected offset pair, length word and layout through
QUAL. Other checks happen on access.

- Use `flags().bits`, `template_length()` and `mapping_quality()`. A missing MAPQ (255) returns None.
- `reference_id()`, `start()`, `mate_reference_id()` and `mate_start()` keep the BAM value -1 for missing. Positions are zero-based. Pass the host header's reference count to `valid_coordinates(count)` to check IDs and lower bounds.
- `sequence().packed` borrows the original bytes. For indices below the sequence length, `seq.code(i)` reads a four-bit code and `seq[i]` reads its ASCII symbol in stored orientation.
- `qname()`, `quality()` and `cigar()` return None on invalid fields and empty views for missing fields. Quality scores are numeric. CIGAR resolves long operations from CG when the placeholder is present. Use `ops[i]` for a CigarOp or `ops.word(i)` for its packed word.
- `tag(78, 77)` looks up NM by ASCII bytes and checks the entire auxiliary section. None indicates a bad key or malformed section. A valid lookup with `found()` false means the key is absent. Use `as_int()` for integer scalars or inspect `kind`, `subtype` and the borrowed little-endian `payload`. Text omits the terminator and arrays omit the subtype and count. `raw_tags()` skips validation.

### Gather records on the GPU

Use `DeviceBamGather` to materialize a selection from one `DeviceBamBatch`.
Supply zero-based Int64 row IDs in device memory. For example, IDs
`[2, 0, 2]` copy the third, first and third records in that order. Each
record keeps its length word, native fields and original reference IDs.

```mojo
from blazeseq import DeviceBamBatch, DeviceBamGather
from max.gpu.host import DeviceBuffer, DeviceContext

def select_rows(
    ctx: DeviceContext,
    mut gather: DeviceBamGather,
    src: DeviceBamBatch,
    ids: DeviceBuffer[.int64],
    count: Int,
    mut dst: DeviceBamBatch,
) raises:
    var required = gather.gather_into(ctx, src, ids, count, dst)
    if required > len(dst.data):
        dst.data = ctx.enqueue_create_buffer[.uint8](required)
        _ = gather.gather_into(ctx, src, ids, count, dst)
```

Create `DeviceBamGather(ctx, max_records=65536)` once and reuse it on
the same context. The limit applies to selected rows including duplicates.
Supply separate destination buffers with at least `count + 1` Int64 offsets.
The byte capacity of the source suffices for a selection without duplicates.
Use only the first `count` IDs and keep inputs unchanged through any retry.

The call synchronizes to return the required byte count. If capacity is
short, the destination stays unchanged. On success, use `dst.num_bytes`
and `dst.num_records` for the active prefixes. An empty selection produces
one zero offset. Invalid IDs, malformed selected boundaries or length words,
overlapping output storage and inadequate offset or scratch space raise
errors. Gathering preserves deferred field validation. Keep the source
dictionary with the result.

### Write a device batch to BAM

Pass a native or gathered device batch and its producing context to the
ordinary BAM writer. Use the same reference dictionary as the source.
This example reuses one device allocation throughout the stream.

```mojo
from blazeseq import BamReader, BamWriter
from max.gpu.host import DeviceContext

def rewrite(src: String, dst: String) raises:
    with DeviceContext() as ctx:
        var stream = BamReader(src, workers=8).device_batches(ctx)
        with BamWriter(dst, stream.header(), workers=8) as writer:
            var pending = stream.next_batch()
            if pending:
                var batch = pending.take()
                while True:
                    writer.write_raw(batch, ctx)
                    if not stream.read_into(batch):
                        break
```

Use a separate output file. Uploads and downloads automatically use two
pinned slots per direction. The reader records an event after each upload.
The writer queues the current download before waiting for the previous
download and writing its records on the CPU. The first call can return
with its transfer still in flight. CPU validation, compression and optional
BAI/CSI indexing keep submission order.

- Use the same context for the whole loop. You can immediately reuse
  `batch` with `stream.read_into(batch)` or enqueue another kernel on
  that stream. The writer retains the device buffers until their transfer
  completes. Flush before overwriting them from a different stream, or
  explicitly order the streams with events.
- The writer stages only active prefixes. Keep batch sizes bounded because
  its two slots grow to fit incoming data and offsets independently of the
  reader's pinned memory budget.
- A transfer or validation error can surface on a subsequent write, flush
  or scope exit. A failed drain stops output and suppresses index publication.
  Use `writer.flush()` to wait for pending writes and flush CPU buffers.
  Check for success after the writer closes.
- A CPU record write drains pending device output first. For a group of
  device writes you can also bind the context with
  `with writer.device_batches(ctx) as output:` and call
  `output.write_raw(batch)`. Leaving that inner scope drains the last
  download. Both forms use the same pipeline.
- The standalone `copy_to_host(ctx)` and `to_device(ctx)` helpers wait for
  completion. For a plain rewrite that needs no device processing, use CPU
  batches to avoid the round trip.

## Tune input and decompression

First check whether the input is seekable and which codec is in use.
Increasing the buffer limit helps a single oversized record. Increasing
the worker count helps only when enough independent BGZF members are
available to decompress in parallel.

### Input limits

Set `capacity` for the initial buffer, `max_capacity` for the maximum SAM line or BAM record body, and `max_header_bytes` for the header. BAM includes the binary reference dictionary in the header limit. A record can span several BGZF blocks.

### Choose a BAM decoder

By default, `BamReader` and `BgzfReader` use `backend=.auto`. They prefer libdeflate and select zlib if the library or a required symbol is unavailable. Use `backend=.libdeflate` to require libdeflate or `backend=.zlib` to skip probing. Both path and byte-source BAM constructors accept this option.

```mojo
from blazeseq import BamReader, BgzfBackend

def main() raises:
    var reader = BamReader("reads.bam", backend=.auto)
    if reader.backend() == BgzfBackend.libdeflate:
        print("Using libdeflate")
    while case .some(row) = reader.next_view():
        print(row.qname())
```

The selection lasts for the reader's lifetime. Allocation errors fail construction. Both decoders check the gzip checksum, compressed member boundary and decoded size. A corrupt block stops the reader at the failing compressed offset. The reader never retries damaged input with another codec.

### Inject a source

- `BamReader(source)` takes BGZF-compressed bytes. For an explicit type annotation,
  use `BamReader[BgzfReader[MemoryReader]]` for compressed in-memory BAM.
- `BamReader(decoded=source)` takes a stream of BAM bytes starting with the
  binary header. Supply an existing `BgzfReader` to retain virtual offsets, or a
  `MemoryReader` containing raw BAM for sequential reading.
- `SamReader(source)` takes decoded SAM text. Pass a `BgzfReader` to retain
  virtual offsets.

### Parallel BGZF decoding

Use `BamReader("reads.bam", workers=4)` for a parallel scan. Both BAM constructors and `BgzfReader` accept `workers` from 1 to 64. The default of 1 keeps decoding serial. The `workers()` method reports the configured task limit. The Mojo runtime schedules those tasks on its CPU pool.

Each libdeflate or zlib call decodes one member on one thread. With multiple workers, BlazeSeq reads ahead by up to four members per worker and decodes independent members concurrently. The reader waits for the batch, delivers verified output in file order and reports errors when it reaches the failed member. Record parsing and user code remain serial. Seeking discards pending output.

Budget about 512 KiB per worker for the compressed and decoded batch buffers, plus codec state and the normal reader buffers. Start with one worker for small indexed regions and pipes where waiting for more input can delay the first result. Ordinary gzip-compressed SAM uses the streaming gzip reader.
