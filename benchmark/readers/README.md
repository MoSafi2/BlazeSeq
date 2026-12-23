# Non-FASTQ reader audit

Local measurements on 20 December 2026 against the branch point `origin/main` at `f2b433a7`.
[All median rates and deltas](results.md) · [Raw samples](samples.tsv) ·
[Migration guide](../../docs/site/src/content/docs/reading.md#other-readers)

## Findings

Use checked views when a pipeline needs selected columns. Call `validate()`
before accepting a complete row. A fast coordinate sum alone says nothing
about unexamined block lists or annotation attributes.

- **FASTA.** Owned throughput changed by +12.8% for short and +25.9% for
  long wrapped plain records. Contiguous views borrow reusable assembly
  storage. For bounded memory use the chunk interface.
- **Annotations.** The combined loop completed three scans of 350,000 rows
  for each format, both optimized and with assertions. Every scan summed
  to 35,000,000. Plain owned GFF3 changed by +92.5% on synthetic rows
  and +148.0% on repeated AGAT fixture 36. Owned GTF changed by
  +3.1% plain and +0.9% gzip. Small changes vary across runs.
- **BED.** Plain selective views changed by +50.0% for BED3 and
  +48.4% for BED12. Owned rates changed by -12.4% and
  -18.9% respectively. Full reads check numeric range and BED12
  block order, bounds, overlap and endpoints. Reusing a BED3 destination
  reached 567.2 MB/s plain.
- **FAI.** Plain views changed by +102.7%. Owned reads changed by
  -26.1% plain and -18.7% gzip. Reusing an entry reached
  896.3 MB/s plain. Full index collection changed by +9.1%
  against the fresh baseline on the same core.
- **Delimited.** The initial 61% plain TSV regression was measured on
  500,000 three-column rows averaging 11.8 bytes including LF. That test
  consumed only the field count. In the optimized LLVM output the main
  loop could discard unused owned bytes. The first modernization passed
  a large optional record back from a separate call and copied offsets
  into the owned record. A separate two-field scan still showed a real
  regression from about 425 to 251 MB/s.
  The revised implementation inlines the conversion, stores up to 32 bytes
  and offsets for eight fields directly in the record and uses bulk copies.
  Longer rows and additional offsets use reusable lists. When a complete
  row fits in one initialized SIMD load, the default policy locates LF and
  separators together. The same width checks apply to both paths. The
  fallback handles refills, longer rows and format-specific line policies.
  Plain count throughput went from 882.0 to 989.2 MB/s.
  Reading two fields went from 417.9 to 682.8 MB/s.
  Keeping all records through EOF reached 272.8 MB/s versus
  98.0 MB/s. Gzip changes were +6.8%,
  +33.7% and +134.9% respectively. These numbers apply to
  the narrow fixture. Main silently discarded columns on the wide fixture,
  so it has no baseline comparison.

There is no regression cutoff. The larger costs above warrant follow-up.
No cross-platform throughput or full format conformance claim is implied.

## Reproduce

From the repository root on Linux, put a clean copy of the baseline package
in a separate directory. The generated benchmark source lives outside both
trees. The include path selects the version.

```bash
base=$(mktemp -d)
git archive f2b433a7 blazeseq | tar -x -C "$base"
pixi run check-readers
pixi run check-borrows
pixi run test
python3 benchmark/readers/bench.py --verify-fields --modes views
python3 benchmark/readers/bench.py --only gff gtf --repro
python3 benchmark/readers/bench.py --baseline "$base" --modes views validate records reuse lookup collect fields retain
python3 benchmark/readers/stream.py
```

The runner uses `pixi run mojo run --Werror -I ...`. The field check
materializes the first row and checks representative values, including BED
block starts, FAI geometry, annotation IDs and the last wide column. Run it
separately because introducing owned access changes generated code for
view-only scans. All timed trials check counts and aggregate lengths,
ends or field counts. The lookup workload also requires a matching key.
For TSV, `fields` checks the first digit of the varying identifier and
the first byte of column three. `retain` moves every record into a
preallocated list, then reads the same bytes after EOF. Both check an
independently computed sum. Retention uses `.records()` on both versions.
The simpler `records` case continues to sum column counts for historical
comparison. It is sensitive to compiler elimination of unused work.

### Measurement conditions

Linux x86-64, Intel Core i7-13700K, Mojo 1.3.0 (421b1046).
Concurrent workers used logical cores 4 for BED3, BED12 and FAI,
6 for narrow TSV and BED6+4, 8 for FASTA, wide and long rows,
10 for GFF3 and GTF, and 12 for AGAT. Separate correctness and memory
probes ran on core 2. Compare versions within each case. The previous
report used different cores for BED6+4 and FAI collection. In particular,
the earlier collection run used an efficiency core.

The runner alternates versions by workload, one warmup then seven measured
trials per version. It times opening and scanning inside Mojo, excluding
compilation. Each input is generated once per workload. Gzip uses level 6,
a single reader and the decompressed byte count for decimal MB/s.
All measurements were repeated with the same two source trees throughout.
BED3 views, AGAT views, TSV field access and owned counts, and 1 MiB
owned rows were repeated to check variability. The tables use the second
set of seven trials for these workloads, including the corresponding
baseline wherever available. [First-pass samples](first-pass.tsv) preserve
the earlier values. The previous column comes from the earlier accepted
measurements. All matching input sizes and hashes were verified.
No CPU frequency control or isolated allocation profiler was used.

`views` reads one numeric field, sequence length or column count. `validate`
adds full checks. `records` creates independent records. `reuse` calls
`read_into`. `lookup` also requests ID or gene_id. Main uses its existing
public loops or direct view calls. The new implementation uses checked reads.
A dash marks a new or noncomparable workload. The synthetic rows are defined
in [bench.py](bench.py). `wide` has 100 columns, `line` has a 1 MiB field,
`bed6plus` has four opaque extras and `agat` repeats the unmodified feature
lines of [fixture 36](../../tests/test_data/agat/gff_syntax/in/36_test.gff)
350 times. Whole-process peak KiB in the TSV includes the Mojo compiler
and runtime. It cannot measure parser allocations in isolation.

For historical context, earlier local runs of for needletail 0.6.3 and
noodles 0.88.0 (noodles-fasta 0.47.0) counted the same records and bases
on the plain short and long inputs. Needletail reached 5,090 and 4,992 MB/s
and noodles reached 1,123 and 3,497 MB/s respectively. These external runners were not rerun. Their timings
include process startup and different ownership work. They are excluded
from the baseline deltas. The library versions here refer to the local
benchmark runners, separate from the [upstream source review](https://github.com/zaeleus/noodles/tree/a1012653c72767e05a8b9afca6dd2f4f6f907ccb).

### Bounded FASTA reads

Fresh processes consumed a single unwrapped sequence with both capacities
set to 65,536 bytes. Every run returned the exact sequence size and a largest
chunk of 65,536 bytes. RSS changed by 24 KiB between the header and end in
all four runs. These are endpoint observations. The high-water mark also
includes JIT compilation.

| Input | RSS before / after (KiB) | Process peak (KiB) |
| --- | ---: | ---: |
| 1 MiB plain | 348068 / 348092 | 348092 |
| 64 MiB plain | 182316 / 182340 | 211544 |
| 1 MiB gzip | 182460 / 182484 | 212088 |
| 64 MiB gzip | 181056 / 181080 | 210168 |

## Audit coverage

| Risk | Regression check |
| --- | --- |
| Lost columns, wrong separators, repeated EOF and wrong byte positions | [Cross-format tests](../../tests/io/test_modern_readers.mojo) and [delimited tests](../../tests/io/test_delimited.mojo) |
| Silent loop termination or truncated gzip | [Subprocess checks](../../scripts/check_readers.py) exercise public paths, damaged trailers, CRC and real loops |
| Stale borrowed bytes and bare iteration | [Compiler checks](../../scripts/check_borrows.py) require specific failures |
| Integer wrap, invalid line geometry, metadata collisions, invalid blocks | [Cross-format tests](../../tests/io/test_modern_readers.mojo), [FAI](../../tests/fai/test_fai_parser.mojo) and [BED](../../tests/bed/test_bed_parser_correctness.mojo) |
| Annotation escapes, phase, syntax, metadata, deferred errors and repeats | [Parser tests](../../tests/gff/test_gff_parser_correctness.mojo), [AGAT fixtures](../../tests/gff/test_agat_fixtures.mojo) and [combined loop](combined.mojo) |
| Wrapped FASTA, split CRLF, partial consumption and memory growth | [FASTA tests](../../tests/fasta/test_fasta_parser_correctness.mojo), cross-format tests and [stream runner](stream.py) |
