# Compact BAM records and specialized field iteration

**22 December 2026 · Intel Core i7-13700K · one worker · warm files**

On 6.4 million chr11 records, iterating all scores and CIGAR operations
took **10.1% less time on views and 8.8% less on reused owners** after
inflation. Including BGZF, the reductions were **1.7% and 2.9%**. Each
chr11 loop finished sooner in all five paired rounds. On the other BAMs
the whole-file reductions were at most 1.0%. The smaller descriptor and
compile-time field specializations were measured together.

Full BAM decoding after inflation took **0.8–1.5% longer** on every
input despite slightly fewer retired instructions. Including BGZF, full
decoding changed by −0.7% to +1.3%. The two plain SAM controls took
2.8–3.2% less time to decode. Five trials on one shared host give limited
evidence for small differences.

For whole BAM, noodles had the lowest median scan time on all four
inputs. BlazeSeq had the lowest full-decode median on chr11, long RNA
and ONT 5mC. Noodles led on HiFi. HTSlib's full workload includes a C++
adapter to materialize the decoded fields. See the [method](#method-and-interpretation)
for the differences in work and compression libraries.

[Raw trials](compact-layout.csv) · [Input hashes and preparation](../../../docs/alignment-phase2.md#reproduction-notes) · [Validation contract](deferred-validation.md)

## Representation

| Inline bytes on x86-64 | Prior | Current |
|---|---:|---:|
| `_BamBounds` | 32 | 16 |
| `AlignmentView` for BAM | 80 | 64 |
| `AlignmentRecord[BAM]` | 72 | 56 |
| Checked quality | 24 | 16 |
| Checked CIGAR | 48 | 40 |
| Checked CIGAR iterator | 32 | 24 |
| SAM view / owner | 208 / 200 | 208 / 200 |
| `DecodedAlignment` | 416 | 416 |

The reader computes CIGAR, SEQ, QUAL and auxiliary starts in `Int` and
checks the body before storing four `UInt32` offsets. A BAM body is bounded
by its signed 32-bit block size. CIGAR arithmetic still uses `Int`.
Checked borrows specialize on `phred33` and `packed` at compile time.
Generic `Alignment` callers use the same methods. Explicit concrete field
types now take the corresponding Boolean parameter.

The 56-byte owner includes the list descriptor. The encoded bytes and
retained names are allocated separately. With natural 8-byte alignment,
a 56-byte descriptor fits one 64-byte cache line at offsets 0 or 8. An
array with a 56-byte stride visits all eight possible offsets. A guaranteed
single-line placement would require a separate alignment and stride choice.

## Reader comparisons

Wall times in ms to EOF. The first three timings are medians ± median absolute deviation across five shuffled trials. The change compares BlazeSeq with the median for [ad1e12d9](https://github.com/MoSafi2/BlazeSeq/commit/ad1e12d939db38895e21ea30eceab13662cfcd41). Negative changes mean less elapsed time.

### After inflation

| Scan | BlazeSeq view | HTSlib | noodles | Prior view | Change |
|---|---:|---:|---:|---:|---:|
| chr11 | 213.91 ± 1.09 | 291.44 ± 0.43 | 214.44 ± 0.11 | 211.83 | +1.0% |
| HiFi | 46.64 ± 0.14 | 49.28 ± 0.23 | 47.65 ± 0.63 | 46.44 | +0.4% |
| Long RNA | 70.71 ± 0.38 | 82.33 ± 0.32 | 71.25 ± 0.08 | 71.79 | -1.5% |
| ONT 5mC | 18.85 ± 0.09 | 16.52 ± 0.03 | 12.95 ± 0.13 | 19.04 | -1.0% |

| Full decode | DecodedAlignment | HTSlib + adapter | noodles RecordBuf | Prior decode | Change |
|---|---:|---:|---:|---:|---:|
| chr11 | 1,223.39 ± 2.60 | 1,190.71 ± 1.26 | 1,565.63 ± 9.02 | 1,209.21 | +1.2% |
| HiFi | 111.04 ± 0.17 | 247.38 ± 0.06 | 91.40 ± 0.30 | 109.92 | +1.0% |
| Long RNA | 281.87 ± 1.02 | 404.86 ± 2.29 | 335.22 ± 0.48 | 279.49 | +0.8% |
| ONT 5mC | 90.77 ± 0.42 | 93.60 ± 0.37 | 121.50 ± 0.42 | 89.40 | +1.5% |

### Whole BAM including BGZF

| Scan | BlazeSeq view | HTSlib | noodles | Prior view | Change |
|---|---:|---:|---:|---:|---:|
| chr11 | 1,814.46 ± 6.06 | 2,034.09 ± 8.09 | 1,777.84 ± 12.93 | 1,804.32 | +0.6% |
| HiFi | 626.98 ± 1.16 | 724.95 ± 2.92 | 613.06 ± 2.35 | 627.23 | 0.0% |
| Long RNA | 380.14 ± 2.22 | 406.99 ± 0.03 | 363.74 ± 2.44 | 375.97 | +1.1% |
| ONT 5mC | 113.60 ± 0.37 | 113.41 ± 0.31 | 104.38 ± 0.53 | 113.64 | 0.0% |

| Full decode | DecodedAlignment | HTSlib + adapter | noodles RecordBuf | Prior decode | Change |
|---|---:|---:|---:|---:|---:|
| chr11 | 2,802.84 ± 15.89 | 2,945.46 ± 17.55 | 3,112.89 ± 17.97 | 2,823.19 | -0.7% |
| HiFi | 701.27 ± 2.46 | 920.01 ± 4.72 | 660.95 ± 3.20 | 692.10 | +1.3% |
| Long RNA | 597.34 ± 5.29 | 725.80 ± 3.10 | 632.48 ± 1.41 | 599.70 | -0.4% |
| ONT 5mC | 185.32 ± 2.42 | 191.67 ± 0.59 | 214.03 ± 0.23 | 184.01 | +0.7% |

### Plain SAM controls

| Scan | BlazeSeq view | HTSlib | noodles | Prior view | Change |
|---|---:|---:|---:|---:|---:|
| chr11 1M | 248.11 ± 1.73 | 220.19 ± 1.47 | 217.06 ± 0.73 | 248.23 | 0.0% |
| Long RNA | 274.45 ± 0.94 | 394.69 ± 1.21 | 209.86 ± 0.61 | 274.19 | +0.1% |

| Full decode | DecodedAlignment | HTSlib + adapter | noodles RecordBuf | Prior decode | Change |
|---|---:|---:|---:|---:|---:|
| chr11 1M | 348.10 ± 1.33 | 369.33 ± 2.03 | 546.18 ± 1.32 | 359.60 | -3.2% |
| Long RNA | 528.65 ± 1.70 | 744.90 ± 2.23 | 516.44 ± 1.37 | 544.06 | -2.8% |

## Reading every score and logical CIGAR operation

BlazeSeq medians in ms on ordinary loops. The view borrows the current bytes. The record path reuses one `AlignmentRecord[BAM]` and copies the encoded row and referenced names. Both consume numeric scores and operation lengths and kinds. This workload compares the two BlazeSeq revisions.

| Input path | BAM | View before | View now | Change | Owner before | Owner now | Change |
|---|---|---:|---:|---:|---:|---:|---:|
| After inflation | chr11 | 525.61 | 472.58 | -10.1% | 647.29 | 590.11 | -8.8% |
| After inflation | HiFi | 132.67 | 131.81 | -0.6% | 138.67 | 136.22 | -1.8% |
| After inflation | Long RNA | 109.32 | 108.58 | -0.7% | 127.50 | 125.32 | -1.7% |
| After inflation | ONT 5mC | 32.39 | 31.71 | -2.1% | 38.42 | 37.49 | -2.4% |
| Whole file | chr11 | 2,102.51 | 2,067.64 | -1.7% | 2,229.24 | 2,165.39 | -2.9% |
| Whole file | HiFi | 711.15 | 710.76 | -0.1% | 715.70 | 709.82 | -0.8% |
| Whole file | Long RNA | 414.41 | 414.36 | 0.0% | 435.65 | 432.61 | -0.7% |
| Whole file | ONT 5mC | 125.96 | 125.31 | -0.5% | 132.93 | 131.67 | -1.0% |

## Retired instructions after inflation

One separate user-mode counter run per workload. Values are instructions per record. The raw CSV also reports cycles.

| BAM | Operation | Prior | BlazeSeq | HTSlib | noodles |
|---|---|---:|---:|---:|---:|
| chr11 | scan | 234.8 | 234.8 | 473.1 | 222.2 |
| chr11 | full | 4,279.1 | 4,237.1 | 3,710.3 | 3,289.2 |
| chr11 | view-loops | 1,442.6 | 1,220.7 | — | — |
| chr11 | record-loops | 1,846.0 | 1,620.1 | — | — |
| HiFi | scan | 645.9 | 644.4 | 3,260.9 | 284.4 |
| HiFi | full | 83,522.2 | 83,479.1 | 222,583.7 | 41,999.3 |
| HiFi | view-loops | 117,329.9 | 89,353.1 | — | — |
| HiFi | record-loops | 121,035.1 | 93,053.5 | — | — |
| Long RNA | scan | 251.1 | 251.0 | 628.7 | 270.0 |
| Long RNA | full | 9,477.8 | 9,434.7 | 16,027.2 | 7,522.5 |
| Long RNA | view-loops | 1,503.4 | 1,442.9 | — | — |
| Long RNA | record-loops | 2,158.7 | 2,095.3 | — | — |
| ONT 5mC | scan | 291.1 | 291.1 | 585.9 | 263.8 |
| ONT 5mC | full | 9,490.7 | 9,451.4 | 9,050.4 | 10,855.2 |
| ONT 5mC | view-loops | 2,011.8 | 1,731.2 | — | — |
| ONT 5mC | record-loops | 2,689.6 | 2,404.9 | — | — |

## Method and interpretation

One Linux x86-64 process at a time, pinned to P-core CPU 8 on an Intel
Core i7-13700K. One reader thread, warm page cache. Each of 112 combinations
ran once to warm up, then five times for wall time. Each round shuffled
the input/workload groups and the readers within each group (Python
`Random(67)`). [measure.c](measure.c) includes process startup, file open,
header, record traversal and teardown. No record formatting or output files
were timed. A separate `perf stat` pass collected user-mode instructions
and cycles on pre-inflated BAM. The CSV preserves execution order.

- **After inflation** uses `gzip -dc input.bam > input.raw` before timing.
  The BAM header, length words, buffered reads and record framing remain.
  HTSlib warns about the missing BGZF EOF marker on this uncompressed stream.
- **Whole BAM** reads the original BGZF files through each library's reader.
  This includes decompression. Different input sizes and buffering paths
  prevent isolating inflate cost by subtracting the two wall times.
- **Scan** counts records through `next_view()`, `sam_read1` with a reused
  `bam1_t`, or noodles `read_record`. They do different amounts of copying,
  parsing and validation. This measures each native reader's scan.
- **Full decode** reuses `DecodedAlignment`, the [HTSlib driver's C++ decoded
  storage](../readers/hts.cpp), or noodles `RecordBuf`. The adapter unpacks
  fields from `bam1_t` and contributes to the HTSlib time. All drivers sum
  base, score, logical CIGAR operation and tag counts.
- **Field loops** sum every numeric score and `256 * op.length + op.kind.code`.
  These exercise checked iteration on both encoded representations. The
  reused owner measures one record at a time. This does not measure cache
  line utilization in an array of retained records.

The four BAM inputs contain 6,412,020 chr11 records, 26,297 records in the
GIAB HiFi prefix, 554,208 long RNA records and 161,955 ONT 5mC records.
The SAM controls use the first million chr11 records and all long RNA
records. The latter was rendered with samtools 1.25
(`samtools view -h --no-PG rna.raw -o rna.sam`, SHA-256
`80a140537f1f27c7826a621da2b2c6cbf1b4eb4172ebe2a3fd22a5fa16039060`).

### Builds and commands

Both BlazeSeq builds use the same drivers with Mojo 1.3.0 (421b1046),
`pixi run mojo build --Werror -O3 -g1 -I <source-root>`, and Pixi
libdeflate 1.27. The previous source root comes from `git archive ad1e12d9
blazeseq`. Only the library source root changes. The stock Bioconda
HTSlib 1.25-ha79157c_0 shared library uses its packaged libdeflate 1.25.
Its SHA-256 is `f307da79dfa51681c8121d400d7080d9c63df6cd091d1fbdac5a17b0789ea1c3`.
The Rust release build uses noodles-bam 0.101.0, noodles-sam 0.96.0,
noodles-bgzf 0.55.0 and libdeflater 1.27.1.

| Driver | Arguments |
|---|---|
| [BlazeSeq after inflation](../stages.mojo) | `input.raw scan 1` or `input.raw full 1` |
| [BlazeSeq whole file](blaze.mojo) | `input.bam scan 1` or `input.bam full 1`, also accepts SAM |
| [BlazeSeq field loops](../field_access.mojo) | `input.bam loops view` or `input.bam loops record`, also accepts raw BAM |
| [HTSlib](../readers/hts.cpp) | `input 1 scan` or `input 1 decode` |
| [noodles](../readers/src/bin/suite.rs) | `input scan 1` or `input full 1` |

### Verification

Every run checked the record count and the workload aggregate against the
[previous measurements](field-access.csv). Separate field-by-field checks
covered all five BlazeSeq read paths and both peers on the sampled chr11
BAM and SAM, RNA and ONT records. On the HiFi sample, the
[nonfinite float formatting issue](../../../docs/alignment-phase2.md#verification)
limits text comparison to HTSlib and BlazeSeq. All timed HiFi readers,
including noodles, completed the full prefix and matched the aggregates.
The 80 malformed inputs retained the same outcomes across ten access paths
in the [validation matrix](deferred-validation.csv).
