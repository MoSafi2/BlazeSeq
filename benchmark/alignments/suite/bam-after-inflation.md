# BAM after inflation

**22 December 2026 · Intel Core i7-13700K · CPU 8 · one worker · warm files**

Compared with [1c1e93b4](https://github.com/MoSafi2/BlazeSeq/commit/1c1e93b4f80f6726c9551976be3886345613a90d),
elapsed time fell **25–43% for borrowed scans** and **22–34% for retained
records** across four BAMs. Full decoding ranged from 3.4% faster to 0.8%
slower. The 1M chr11 control overlaps the complete chr11 file.

[350 timings and 210 counter trials](bam-after-inflation.csv) · [Validation contract](deferred-validation.md) · [Input hashes](../../../docs/alignment-phase2.md#reproduction-notes)

## Encoded scan

Median wall milliseconds ± median absolute deviation over five runs.
Each scan counts records. The API determines how much work is done per row.

| Input | Records | Before | AlignmentView | Change | HTSlib | noodles |
|---|---:|---:|---:|---:|---:|---:|
| chr11 | 6,412,020 | 388.39 ± 1.00 | 221.47 ± 0.40 | -43.0% | 306.13 ± 2.07 | 226.15 ± 0.36 |
| HiFi | 26,297 | 61.25 ± 0.16 | 45.99 ± 0.11 | -24.9% | 49.81 ± 0.42 | 47.89 ± 0.23 |
| Long RNA | 554,208 | 94.15 ± 0.48 | 62.75 ± 0.47 | -33.3% | 74.95 ± 0.40 | 63.32 ± 0.23 |
| ONT 5mC | 161,955 | 24.46 ± 0.10 | 17.34 ± 0.06 | -29.1% | 14.68 ± 0.17 | 11.18 ± 0.07 |
| 1M chr11 | 1,000,000 | 72.70 ± 0.26 | 46.30 ± 0.40 | -36.3% | 55.78 ± 0.57 | 41.60 ± 0.47 |

- [BlazeSeq](../../../blazeseq/bam/reader.mojo) returns an 80-byte borrowed view. It checks field bounds through QUAL and borrows the header dictionary. The previous 208-byte view included decoded scalars, resolved names and CIGAR statistics.
- [noodles-bam 0.101.0](../readers/src/bin/suite.rs) uses `read_record` with a reusable packed record and a 256 KiB input buffer.
- [Bioconda HTSlib 1.25](../readers/hts.cpp) uses `sam_read1` with a reusable `bam1_t`. It also checks reference IDs and some CIGAR conditions at this point.

ONT 5mC is the smallest file at 123.5 MB inflated. Its BlazeSeq scan takes
about as long as framing alone. Startup and input remain in both passes.
The measurements do not separate the causes of the remaining gap.

## Retention and validation

`read_into(AlignmentRecord)` copies the packed bytes and referenced names
into reusable storage and sums sequence lengths. Framing sums raw body
sizes. The checked scan calls `validate()` on each view and sums the same
body sizes. Each column is a separate pass.

| Input | Retain before | AlignmentRecord | Change | Frame now | Validate before | Validate now |
|---|---:|---:|---:|---:|---:|---:|
| chr11 | 459.87 ± 1.91 | 304.48 ± 0.14 | -33.8% | 209.12 ± 0.68 | 590.31 ± 3.99 | 528.59 ± 2.12 |
| HiFi | 66.73 ± 0.07 | 52.21 ± 0.06 | -21.8% | 47.55 ± 0.35 | 62.67 ± 0.29 | 58.22 ± 0.18 |
| Long RNA | 109.99 ± 0.36 | 77.69 ± 0.19 | -29.4% | 62.21 ± 0.56 | 123.25 ± 0.93 | 117.17 ± 0.54 |
| ONT 5mC | 30.18 ± 0.24 | 22.50 ± 0.43 | -25.5% | 17.28 ± 0.03 | 40.67 ± 0.28 | 39.03 ± 0.24 |
| 1M chr11 | 84.76 ± 0.55 | 59.18 ± 0.37 | -30.2% | 43.90 ± 0.43 | 104.29 ± 0.32 | 96.00 ± 0.18 |

## Full decoding

BlazeSeq uses `read_into(DecodedAlignment)`. noodles uses `read_record_buf`.
HTSlib includes the suite's C++ adapter to expand packed bases, qualities,
operations and tags. Each driver sums the four field counts.

| Input | Before | DecodedAlignment | Change | HTSlib + adapter | noodles |
|---|---:|---:|---:|---:|---:|
| chr11 | 1,302.76 ± 6.04 | 1,258.72 ± 7.74 | -3.4% | 1,205.06 ± 2.14 | 1,579.01 ± 5.12 |
| HiFi | 110.61 ± 0.34 | 111.34 ± 0.72 | +0.7% | 247.79 ± 0.55 | 93.93 ± 0.26 |
| Long RNA | 274.55 ± 0.66 | 276.79 ± 0.40 | +0.8% | 397.33 ± 0.67 | 328.54 ± 0.55 |
| ONT 5mC | 89.53 ± 0.65 | 87.65 ± 0.08 | -2.1% | 91.77 ± 0.10 | 120.05 ± 0.82 |
| 1M chr11 | 216.59 ± 2.17 | 207.63 ± 0.87 | -4.1% | 196.14 ± 0.24 | 254.03 ± 0.63 |

## Retired user instructions per record

Median of three separate `perf stat` trials. The chr11 view dropped from
800 to 235 instructions. Full decoding still checks the entire record.
HiFi full decoding retired 4.4% more instructions with a 0.7% wall-time
increase. Instruction count alone cannot predict throughput.

| Input and operation | Before | BlazeSeq | HTSlib | noodles |
|---|---:|---:|---:|---:|
| chr11 · scan | 800.1 | 234.8 | 473.1 | 222.2 |
| chr11 · encoded | 1,015.5 | 506.2 | — | — |
| chr11 · full | 4,290.6 | 4,252.3 | 3,710.3 | 3,289.2 |
| HiFi · scan | 14,210.7 | 645.2 | 3,260.9 | 284.4 |
| HiFi · encoded | 17,730.1 | 4,212.8 | — | — |
| HiFi · full | 80,881.9 | 84,407.2 | 222,583.7 | 41,999.3 |
| Long RNA · scan | 1,315.7 | 251.0 | 628.7 | 270.0 |
| Long RNA · encoded | 1,785.0 | 771.4 | — | — |
| Long RNA · full | 9,502.5 | 9,481.4 | 16,027.2 | 7,522.5 |
| ONT 5mC · scan | 1,094.3 | 291.1 | 585.9 | 263.2 |
| ONT 5mC · encoded | 1,585.2 | 832.8 | — | — |
| ONT 5mC · full | 9,662.0 | 9,486.7 | 9,050.6 | 10,855.2 |
| 1M chr11 · scan | 810.4 | 242.8 | 476.2 | 223.1 |
| 1M chr11 · encoded | 1,027.4 | 515.7 | — | — |
| 1M chr11 · full | 4,309.9 | 4,272.8 | 3,718.5 | 3,298.7 |

## Method

- Inflate once outside timing. Confirm SHA-256, record counts and per-mode aggregates against the preceding run. Bare BAM has no BGZF EOF marker, so the HTSlib warning is expected. The separate differential tests compare actual fields.
- Use Mojo 1.3.0 with `pixi run mojo build --Werror -O3 -g1 -I . benchmark/alignments/stages.mojo -o stages`. Build the same [driver](../stages.mojo) against each checkout. The baseline already used these flags.
- Use the locked Rust dependencies with release optimizations and debug information. Link the C++ driver to the distributed HTSlib library. The measured `libhts.so.1.25` SHA-256 was `f307da79dfa51681c8121d400d7080d9c63df6cd091d1fbdac5a17b0789ea1c3`.
- Pin [measure](measure.c) and its child to CPU 8. Pass `file.raw scan 1` or `file.raw full 1` to BlazeSeq and noodles, and `file.raw 1 scan` or `file.raw 1 decode` to the HTSlib driver. Include startup, header, buffered reads and teardown.
- Shuffle one warm-up and five timed rounds. Separately collect three rounds with `perf stat -e cpu_core/instructions/u,cpu_core/cycles/u`. The CSV preserves run order. The main group covers the four files. The controls group covers the matching prefix plus framing and validation on all inputs. Borrow checks ran concurrently with part of the controls on this shared host. Treat small timing differences as inconclusive.
