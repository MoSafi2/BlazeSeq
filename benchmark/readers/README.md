# Non-FASTQ reader benchmarks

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

## Audit coverage

| Risk | Regression check |
| --- | --- |
| Lost columns, wrong separators, repeated EOF and wrong byte positions | [Cross-format tests](../../tests/io/test_modern_readers.mojo) and [delimited tests](../../tests/io/test_delimited.mojo) |
| Silent loop termination or truncated gzip | [Subprocess checks](../../scripts/check_readers.py) exercise public paths, damaged trailers, CRC and real loops |
| Stale borrowed bytes and bare iteration | [Compiler checks](../../scripts/check_borrows.py) require specific failures |
| Integer wrap, invalid line geometry, metadata collisions, invalid blocks | [Cross-format tests](../../tests/io/test_modern_readers.mojo), [FAI](../../tests/fai/test_fai_parser.mojo) and [BED](../../tests/bed/test_bed_parser_correctness.mojo) |
| Annotation escapes, phase, syntax, metadata, deferred errors and repeats | [Parser tests](../../tests/gff/test_gff_parser_correctness.mojo), [AGAT fixtures](../../tests/gff/test_agat_fixtures.mojo) and [combined loop](combined.mojo) |
| Wrapped FASTA, split CRLF, partial consumption and memory growth | [FASTA tests](../../tests/fasta/test_fasta_parser_correctness.mojo), cross-format tests and [stream runner](stream.py) |
