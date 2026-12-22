# SAM and BAM validation on encoded reads

`AlignmentView` borrows the row. `AlignmentRecord` owns its bytes and any
referenced BAM names. Both check packed BAM field boundaries on read,
following the noodles `Record` approach. `DecodedAlignment` validates
every field before replacing the previous record.

[Current measurements](compact-layout.md) · [Field access and retained storage](field-access.md) · [Earlier post-inflation measurements](bam-after-inflation.md) · [Validation probes](deferred-validation.csv)

| Operation | Checks and failure behavior |
|---|---|
| `BamReader.next_view()`, `next_record()`, `read_into(AlignmentRecord)` | Check the 32-byte core, nonnegative sequence length and space through QUAL. Header and BGZF checks still apply. |
| `row.to_record()`, `AlignmentRecord.replace(row)`, implicit borrow | Preserve deferred checks. Out-of-range reference IDs survive copying and raise on access. |
| `flags()`, `mapping_quality()`, `template_length()`, `sequence()`, `sequence_length()`, `raw_tags()` | Read bounded data without scanning names, operations, scores or tags. Raw auxiliary bytes can be malformed. |
| `qname()`, reference and mate names, IDs and positions | Check the requested field. A borrowed BAM numeric ID lookup needs only the dictionary length. |
| `cigar()`, `cigar()[i]` | Resolve a matching CG placeholder, then check only the indexed opcode. Span calculations and coordinate projections validate the full logical CIGAR. |
| `quality()`, `phred(i)` | Borrow scores in constant time. Indexing checks the selected score and the first missing marker. Pileup validates all scores once per active row. |
| `for`, `checked()`, `values()`, `decode_into()` | Validate the entire selected field before iteration or output. A checked field supports formatting and repeated use. |
| `cursor().next_score()`, `cursor().next_op()` | Consume a valid prefix. Report invalid scores and opcodes with an index. Verify missing quality before returning empty and CIGAR length at exhaustion. |
| `tags()`, `tag("NM")` | Check the entire tag section. A malformed suffix after NM raises. |
| `row.validate()` | Finish deferred checks without materializing fields. |
| `DecodedAlignment(row)`, `decoded.replace(row)`, `next_decoded()`, `read_into(DecodedAlignment)` | Validate before writing. Failure preserves the previous destination. |

Reader failures raise `ParseError` with record and position context and
stop normal advancement. A deferred failure raises at the accessor or
conversion and leaves the reader usable. Generic `Alignment` functions
that use fallible fields must handle errors or declare `raises`.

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

Save `tags()`, `quality().checked()` or `cigar().checked()` for repeated
passes. On x86-64, a borrowed BAM view holds four 32-bit offsets and
three spans (64 bytes). `reader.Record()` selects a 56-byte BAM owner or
a 200-byte SAM owner, plus owned storage. A borrowed SAM view is 208 bytes.

## Field boundaries

- [BAM](../../../blazeseq/bam/decode.mojo) reads `l_read_name`,
  `n_cigar_op` and `l_seq` from the core. The first auxiliary byte is at
  `32 + l_read_name + 4 * n_cigar_op + ceil(l_seq / 2) + l_seq`.
  Only a two-operation `l_seq S`, `m N` placeholder can trigger auxiliary
  traversal during CIGAR access. Encoded tags retain CG. Decoded tags
  omit a consumed CG.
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
| BAM | 44 | 9 | 5 | 34 | 39 |
| SAM | 36 | 20 | 28 | 7 | 35 |

BlazeSeq rejected all four BAM inputs rejected by noodles on native read
and one additional input with an extra byte in the DEFLATE payload.
HTSlib rejected five cases that both encoded readers returned. Three use
invalid reference IDs, one mismatches CIGAR and SEQ, and one truncates
the tag section after a CIGAR placeholder. BlazeSeq rejects them on field
access, explicit validation and full decode.

The BAM access probe requests names, IDs, positions, CIGAR, quality and
tags. The SAM access probe requests tags after the ordinary field scan.
On both formats, these probes, `record.validate()` and decoded reads
agreed on all cases and caught every rejection by either peer.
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
