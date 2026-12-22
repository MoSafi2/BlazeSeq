# SAM and BAM validation on encoded reads

`AlignmentView` borrows the encoded row. `AlignmentRecord` owns the same
representation. Both defer auxiliary checks until typed access, following
the distinction between noodles `Record` and `RecordBuf`. BlazeSeq keeps
the checks needed by its infallible accessors and coordinate operations.

| Operation | Checks and failure behavior |
|---|---|
| `next_view()`, `next_record()`, `read_into(AlignmentRecord)` | Check required fields. An unused malformed tag can pass through. The same applies to indexed queries and encoded iteration. |
| `row.to_record()`, `AlignmentRecord.replace(row)`, implicit borrow | Preserve the tag state. Copying an encoded row never forces a tag walk. |
| `row.raw_tags()` | Return the bounded byte span. Its contents can be malformed. |
| `row.validate()` | Finish deferred structural checks without materializing fields. |
| `row.tags()`, `row.tag("NM")` | Check the entire section before publishing a typed collection or a single field. Even a bad suffix after NM raises. |
| `DecodedAlignment(row)`, `decoded.replace(row)` | Check tags before writing. A failed replacement leaves every old field intact. |
| `read_into(DecodedAlignment)`, `next_decoded()` | Check the complete record in the reader, then materialize without a second validation pass. |

Reader failures raise `ParseError` with record and position context and
stop normal advancement. A deferred failure raises at the accessor or
conversion and leaves the reader usable. Generic
`Alignment.tags()` can now raise. Concrete `DecodedAlignment.tags()`
continues to borrow the materialized fields without throwing.

## Filtering before access

```mojo
from blazeseq import BamReader

def main() raises:
    var reader = BamReader("reads.bam")
    while case .some(row) = reader.next_view():
        if row.flags().is_unmapped():
            continue
        var tags = row.tags()
        if case .some(nm) = tags.get("NM"):
            print(row.qname(), nm.as_int())
```

Use the same `tags` for several `get` calls. Deferred rows are immutable.
Repeated calls to `row.tag(...)`, `row.tags()` or `row.validate()` repeat
the check. The checked collection borrows the original bytes. Its lookups
remain linear. The encoding and validation state share the old encoding
byte. On this build the view remains 208 bytes and the owner 200 bytes.

## Which checks run early

- Both readers retain framing, header, layout, reference, coordinate,
  QNAME, CIGAR, sequence and quality checks. BGZF integrity checks stay
  in the decompressor. Index construction and pileup use these guarantees.
- [BAM](../../../blazeseq/bam/decode.mojo) skips the ordinary auxiliary
  section. A leading full-length soft clip triggers an eager walk. A
  matching long-CIGAR placeholder must resolve before computing spans.
  The validator uses a width table for scalar payloads and separate
  bounded handling for strings and arrays.
- [SAM](../../../blazeseq/sam/scan.mojo) checks field shape, printable
  bytes, type, character values, hex parity, array values and possible
  integer overflow. SIMD checks ASCII while finding separators. Key
  grammar, duplicates, hex digits, short integer syntax and float parsing
  can wait. A tab still ends an optional field.
- [Typed access](../../../blazeseq/alignment/tags.mojo) reuses the same
  format validators as decoded reads. Tag-specific interpretation such as
  MM semantics and BAM Z-to-UTF-8 conversion still belongs to the accessor.

## Rejection probes

[800 outcomes](deferred-validation.csv) from [80 inputs](validation_matrix.py).
The 10 paths include five BlazeSeq operations, HTSlib 1.25 native read
and auxiliary traversal, and noodles-bam 0.101.0 / noodles-sam 0.96.0
native read, field access and direct `RecordBuf` decoding.

| Input | Cases | Either peer rejects on read | BlazeSeq encoded rejects | Deferred failures | Typed or decoded rejects |
|---|---:|---:|---:|---:|---:|
| BAM | 44 | 9 | 24 | 15 | 39 |
| SAM | 36 | 20 | 28 | 7 | 35 |

The runner checks each case individually. Both encoded paths rejected
every native peer rejection. `view.tags()`, `record.validate()`
and full decoding agreed and caught every peer access or decode rejection.
The probes include controls. Warnings count as returned rows. The
selected cases cannot establish universal equivalence or error rates.
BAM control bytes in a Z value and a zero-length CIGAR operation remain
accepted in the probes. SAM now rejects nonprintable Z text.

## Historical whole-file timings

These results describe [`e40755af`](https://github.com/MoSafi2/BlazeSeq/commit/e40755af35955e0d910f25f281bc26f39ef4ba17).
The Strict column records an eager reader option removed after that run.

Median elapsed milliseconds over five measured rounds. The baseline is
[`048d9a1a`](https://github.com/MoSafi2/BlazeSeq/commit/048d9a1a9a0d82cd32d952052d7ec34d4a15571a).
View counts `next_view()` results. Encoded reuses `AlignmentRecord` and
sums sequence lengths. Full reuses `DecodedAlignment` and sums base,
quality, CIGAR operation and tag counts. Percentages show elapsed time
relative to the baseline. Negative values mean less time.

| Input | View before → default | Encoded before → default | Full before → e40755af |
|---|---:|---:|---:|
| chr11.bam | 2238.3 → 2002.9 (-10.5%) | 2348.5 → 2109.2 (-10.2%) | 2809.6 → 2819.7 (+0.4%) |
| hifi.bam | 644.6 → 642.7 (-0.3%) | 649.5 → 647.7 (-0.3%) | 693.1 → 693.6 (+0.1%) |
| rna.bam | 453.4 → 414.6 (-8.6%) | 472.6 → 435.7 (-7.8%) | 599.4 → 596.0 (-0.6%) |
| ontmod.bam | 140.7 → 121.4 (-13.7%) | 146.6 → 128.2 (-12.6%) | 186.8 → 185.9 (-0.5%) |
| hg.bam | 351.2 → 314.8 (-10.4%) | 369.0 → 332.5 (-9.9%) | 441.2 → 442.1 (+0.2%) |
| hg.sam | 237.5 → 225.7 (-5.0%) | 254.9 → 243.5 (-4.5%) | 330.8 → 326.0 (-1.4%) |

Native scan medians on the same core. HTSlib reuses `bam1_t` and noodles reuses `Record`.
Each column counts rows. Validation and ownership differ by library.

| Input | Default | Strict | HTSlib | noodles |
|---|---:|---:|---:|---:|
| chr11.bam | 2002.9 | 2216.7 | 1868.5 | 1805.2 |
| hifi.bam | 642.7 | 643.9 | 625.6 | 620.7 |
| rna.bam | 414.6 | 445.1 | 386.2 | 371.7 |
| ontmod.bam | 121.4 | 138.3 | 110.0 | 106.8 |
| hg.bam | 314.8 | 348.6 | 288.4 | 277.5 |
| hg.sam | 225.7 | 232.3 | 214.7 | 207.2 |

Default scans saved the most time on ONT 5mC and short reads. The
HiFi prefix has only 26,297 records in 256 MiB. Skipping per-record work
had little effect there. Both peers still led on native scans. Full
decoding changed little, as it continues to validate all fields.

## Reproduction and limits

[Raw trials in execution order](deferred-trials.csv) · [Input hashes and prefix recipe](../../../docs/alignment-phase2.md#reproduction-notes) · [Measured driver](https://github.com/MoSafi2/BlazeSeq/blob/e40755af35955e0d910f25f281bc26f39ef4ba17/benchmark/alignments/suite/blaze.mojo)

- Linux x86-64, Core i7-13700K, logical CPU 8, one worker, warm files.
  One untimed warm-up round followed by five measured rounds, seed 67.
  The core was shared with the OS. Other checks ran on separate cores
  during part of the run. The file-open and teardown costs are included.
  The HiFi full run in round 1 took 839 ms wall and 714 ms CPU. All
  observations are retained. Treat small changes as inconclusive.
- Use the [suite setup](README.md), then run `pixi run alignment-build`
  and `pixi run alignment-validation`. Toolchain and inputs match the
  [preceding peer comparison](phase2-peers.md#reproduction). The last two
  inputs represent the same first million chr11 records.
- See the [original benchmark instructions](https://github.com/MoSafi2/BlazeSeq/blob/e40755af35955e0d910f25f281bc26f39ef4ba17/benchmark/alignments/suite/deferred-validation.md#reproduction-and-limits)
  for the two revisions and workloads used in the timing comparison.
