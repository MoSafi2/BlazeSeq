# 🔥 BlazeSeq

**High-Performance FASTX Parsing for Mojo — Zero-Copy to GPU**

[![Run Mojo tests](https://github.com/MoSafi2/BlazeSeq/actions/workflows/run-tests.yml/badge.svg?branch=main)](https://github.com/MoSafi2/BlazeSeq/actions/workflows/run-tests.yml)
[![Build and deploy docs](https://github.com/MoSafi2/BlazeSeq/actions/workflows/docs.yml/badge.svg)](https://github.com/MoSafi2/BlazeSeq/actions/workflows/docs.yml)
[![Docs](https://img.shields.io/badge/docs-GitHub_Pages-blue)](https://mosafi2.github.io/BlazeSeq/)
[![Mojo](https://img.shields.io/badge/Mojo-1.3+-fire)](https://mojolang.org)
[![License](https://img.shields.io/badge/License-MIT-green)](LICENSE)

BlazeSeq reads FASTQ, FASTA, FAI, BED, GFF3 and GTF. Use borrowed FASTQ views, packed records or columnar batches for GPU transfer. See the [Python bindings](python/README.md) for wheel usage.

## Migrating to Mojo 1.3

Use Mojo 1.3 or newer and MAX 26.8 or newer. From a checkout run `pixi install`, then `pixi run mojo run -I . examples/checked_fastq.mojo tests/test_data/fastq_parser/example.fastq`.

| Previous type | Import from `blazeseq` |
| --- | --- |
| FastqParser | FastqReader |
| FastaParser | FastaReader |
| FaiParser | FaiReader |
| BedParser | BedReader |
| Gff3Parser | Gff3Reader |
| GtfParser | GtfReader |

Format modules now end in `.reader`. The byte-source trait is still `Reader`. Both FASTQ and FASTA drop `ParserConfig`. Use named compile-time flags such as `check_ascii=True`. FASTQ also accepts `check_quality` and `grow`. Pass size limits and the quality schema at runtime.

### Read a file

```mojo
from blazeseq import FastqReader

def main() raises:
    var reader = FastqReader("reads.fastq")
    for record in reader.records():
        print(record.id(), len(record))
```

Owned records pack all three fields together. For a borrowed view use `for index, row in reader.views().enumerate()`. Finish using the view before advancing. Borrowed `.zip()` stops with the shorter input. It cannot verify matching counts.

### Propagate errors

```mojo
from blazeseq import FastqReader

def main() raises:
    var reader = FastqReader[check_ascii=True, check_quality=True](
        "reads.fastq.gz", schema="sanger", threads=4, capacity=262144
    )
    while case .some(row) = reader.next_view():
        print(row.id(), len(row))
```

Checked FASTQ methods return an optional value at clean EOF and raise `ParseError` on failure. Use `next_record()` or `next_batch(4096)` for owned results. Ordinary single-reader loops print a diagnostic and stop on error because the iterator protocol cannot forward typed parse errors. Use checked reads when completeness matters.

For reusable storage, call `reader.read_into(record)` or `reader.read_into(batch)`. A false result leaves previous contents intact. After a later record fails, a batch keeps the successful prefix of the current read. The reader's `batch_size` limits records per read. The batch constructor's `capacity`, `avg_id_length` and `avg_read_length` only reserve space.

For gzip input, a checked batch read keeps complete rows already added to the batch. A failed decompression call contributes no new bytes. The number of rows available before a checksum error can therefore depend on buffer size. A retained row alone does not establish that its gzip member passed validation.

### Read paired files

```mojo
from blazeseq import PairedFastqReader

def main() raises:
    with PairedFastqReader("R1.fq.gz", "R2.fq.gz", threads=4) as pairs:
        for left, right in pairs:
            print(left.id(), right.id())
```

Advance both mates together through the scoped loop or `reader.next_view()`. The individual readers and completion state are private. The pair scope checks counts only. Leaving early reports incomplete traversal without draining either input. Direct `while case .some(pair) = reader.next_view()` checks counts when driven to exhaustion. Pair errors identify the shorter side and position.

The path constructor probes content. One thread selects streaming zlib for gzip, zero selects automatic parallelism, and larger budgets allow rapidgzip-mojo 0.2.0 on seekable gzip. Plain input ignores the budget. Pipes stay serial. Paired files share one budget. Python exposes `blazeseq.reader(path, threads=1)` and raises exceptions on malformed records.

### Write records

```mojo
from blazeseq import FastqReader, open_writer

def main() raises:
    var reader = FastqReader("input.fastq")
    with open_writer("output.fastq.gz", level=3) as writer:
        while case .some(record) = reader.next_view():
            writer.write(record)
```

A path opens for truncation. A `.gz` suffix selects serial gzip. Override
with `compression=.plain` or `compression=.gzip`. Gzip accepts levels 0
through 9 and defaults to zlib's setting. Level 0 still creates a gzip
stream. Plain output ignores the level.

Pass an open `FileHandle` or a `List[Byte]` to borrow it instead. Both
default to plain bytes. Files remain open and lists retain their previous
contents with new bytes appended. Leave the destination untouched until
the scope exits.

```mojo
from blazeseq import FastqRecord, open_writer

def main() raises:
    var output = List[Byte]()
    with open_writer(output) as writer:
        writer.write(FastqRecord("r1", "ACGT", "IIII"))
    print(len(output))
```

Records include their own terminators. Strings and `write_bytes(span)`
receive no extra separators. Pass an ID without its FASTQ marker to the
three-field constructor. The four-line string constructor consumes one
leading marker. A record, view or batch can be reused after `write` returns.

Use `flush()` for midstream visibility. Automatic drains leave compression
running. `bytes_written()` counts source bytes acknowledged by the backend,
excluding pending bytes. Scope exit drains the buffer and finishes gzip
even on early return. A body exception takes precedence over errors during
cleanup. Failed output is terminal and may be partial. Check for success
after leaving the scope.

For custom destinations implement `WriterBackend.write_once(mut self,
data: Span[Byte, _]) raises -> Int`. Return the number of source bytes
accepted synchronously. A nonempty span requires positive progress.
Optional `flush` and `close` hooks default to no-ops. Release resources
independently of successful completion. Use `with BufferedWriter(backend^)
as writer` or `with BufferedWriter(GzipEncoder(backend^)) as writer`.
A helper receiving the scoped handle can take `mut writer: WriterHandle[S]`
with `S: WriterBackend`.

The old `buffered_writer_for_*` constructors, `MemoryWriter` and
`GZWriter` are replaced by `open_writer`. Custom backends migrate from
`write_from_buffer` to `write_once`. The output scope is single-use.
Only its handle exposes checked writes.

## Benchmarks

Throughput (file-based and in-memory) and comparison with needletail, seq_io, and kseq. See [benchmark/README.md](benchmark/README.md) for commands and details.

## Documentation

- API Reference: [https://mosafi2.github.io/BlazeSeq/](https://mosafi2.github.io/BlazeSeq/)
- The site is generated with [Modo](https://mlange-42.github.io/modo/) (plain markdown from `mojo doc` output) and [Astro Starlight](https://starlight.astro.build/).
- Examples: `examples/` directory includes parser usage, writer, and GPU alignment

## Limitations

- No multi-line FASTQ support — Records must fit four lines (standard Illumina/ONT format)
- No random seek within FASTQ/FASTA streams — sequence parsers are sequential; use `MemoryReader` for repeated scans. `.fai` index metadata is parsed separately with `FaiReader`.
- Python package is wheel-only (no source build of the extension on install)

## Testing

Run the test suite with pixi:

```bash
pixi run test
pixi run check-writer

# Cross-compile the GPU example and tests (GPU hardware not required).
pixi run check-gpu

# Execute device-transfer and alignment tests (compatible GPU required).
pixi run test-gpu
```

Tests use the same valid/invalid FASTQ corpus as [BioJava](https://github.com/biojava/biojava/tree/master/biojava-genome%2Fsrc%2Ftest%2Fresources%2Forg%2Fbiojava%2Fnbio%2Fgenome%2Fio%2Ffastq), [Biopython](https://biopython.org/), and [BioPerl](https://bioperl.org/) FASTQ parsers. Multi-line FASTQ is not supported.

## Project History

BlazeSeq is a ground-up rewrite of MojoFastTrim (archived [MojoFastTrim](https://github.com/MoSafi2/BlazeSeq/tree/MojoFastTrim)), redesigned for:

- Unified parser architecture (one parser, three modes)
- GPU-oriented batch types
- Compile-time configuration

## Acknowledgements

The parsing algorithm is inspired by the parsing approach of rust-based [needletail](https://github.com/onecodex/needletail). It was further optimized to use first-class SIMD support in mojo.

## License

This project is licensed under the MIT License.
