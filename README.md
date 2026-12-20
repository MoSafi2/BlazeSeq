# 🔥 BlazeSeq

**Streaming bioinformatics I/O for Mojo**

[![Run Mojo tests](https://github.com/MoSafi2/BlazeSeq/actions/workflows/run-tests.yml/badge.svg?branch=main)](https://github.com/MoSafi2/BlazeSeq/actions/workflows/run-tests.yml)
[![Build and deploy docs](https://github.com/MoSafi2/BlazeSeq/actions/workflows/docs.yml/badge.svg)](https://github.com/MoSafi2/BlazeSeq/actions/workflows/docs.yml)
[![Docs](https://img.shields.io/badge/docs-GitHub_Pages-blue)](https://mosafi2.github.io/BlazeSeq/)
[![Mojo](https://img.shields.io/badge/Mojo-1.3+-fire)](https://mojolang.org)
[![License](https://img.shields.io/badge/License-MIT-green)](LICENSE)

BlazeSeq reads FASTQ, FASTA, FAI, BED, GFF3, GTF, SAM and BAM. Use borrowed FASTQ views, packed records or columnar batches for GPU transfer. See the [Python bindings](python/README.md) for wheel usage.

## Reading alignments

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

Try `pixi run mojo run -I . examples/checked_alignments.mojo bam tests/test_data/alignment/reads.bam`. Change `bam` to `sam` and use `reads.sam` for the text equivalent.

## Quick start

Use Mojo 1.3 or newer and MAX 26.8 or newer. From a checkout, run the supplied example with Pixi.

```bash
pixi install
pixi run mojo run -I . examples/checked_fastq.mojo tests/test_data/fastq_parser/example.fastq
```

The sample contains three reads of 25 bases each. To write them to a new gzip file, run the [streaming writer example](examples/example_fastq_writer.mojo).

```bash
pixi run mojo run -I . examples/example_fastq_writer.mojo tests/test_data/fastq_parser/example.fastq copy.fastq.gz
```

## Stream FASTQ to gzip

```mojo
from blazeseq import FastqReader, open_writer

def main() raises:
    var reader = FastqReader("input.fastq")
    with open_writer("output.fastq.gz", level=3) as writer:
        while case .some(record) = reader.next_view():
            writer.write(record)
```

The reader detects gzip from the input bytes. The writer selects gzip for a `.gz` path. Use `compression=.plain` or `compression=.gzip` to override the suffix. Opening an output path truncates it. The example program checks for an existing file first.

Use checked reads for conversions. A malformed record raises an error and a healthy writer finishes the records already supplied. A readable gzip file can therefore contain only part of the input. Report success after the `with` block.

## Read FASTA, FAI, BED, GFF3, GTF and delimited files

Use `next_view()` to inspect selected fields and `view.validate()` to check the whole row. For independent records use `next_record()` or reuse storage with `read_into(record)`. Checked reads return an empty optional or false at clean EOF. Ordinary `.views()` and `.records()` loops stop after reporting a read error to stderr.

```mojo
from blazeseq import BedReader

def main() raises:
    var reader = BedReader[6]("peaks.bed.gz")
    while case .some(row) = reader.next_view():
        row.validate()
        print(row.chrom(), row.chrom_start(), row.chrom_end())
```

BED defaults to three standard columns and preserves the rest as extras. For long FASTA sequences, use `next_header()` and `next_chunk()`. See the [migration guide](docs/site/src/content/docs/reading.md#other-readers), [runnable examples](examples/checked_readers.mojo) and [reader benchmarks](benchmark/readers/README.md).

## Choose a FASTQ access mode

| Goal | Checked call | Ordinary iteration |
| --- | --- | --- |
| Inspect fields before advancing | `reader.next_view()` | `reader.views()` |
| Keep an independent record | `reader.next_record()` | `reader.records()` |
| Process a group of reads | `reader.next_batch(4096)` | `reader.batches()` |
| Reuse an existing record or batch | `reader.read_into(value)` | Use a `while` loop |

Checked calls raise on failure. Ordinary single-reader loops report errors to standard error and stop. See the [access mode example](examples/example_parser.mojo) and [paired reader guide](docs/site/src/content/docs/reading.md#read-paired-files).

FASTQ input buffers start at 256 KiB and double as needed up to 256 MiB per reader. Set `capacity` and `max_capacity` to equal byte counts for a fixed buffer. Use checked reads or iteration to detect EOF. [Read about long records and quality decoding](docs/site/src/content/docs/reading.md#read-long-records).

## Budget gzip workers

`FastqReader("reads.fastq.gz")` uses serial decompression by default. For seekable gzip files, pass `threads=4` to request four decompression workers. Explicit `threads=0` requests all detected logical cores **per independent reader**. In a pipeline, choose a fixed budget that leaves CPU time for downstream work. [See how paired files share workers](docs/site/src/content/docs/reading.md#budget-gzip-workers).

## Stage FASTQ for a GPU

Use `reader.device_batches(ctx)` for complete records or `reader.device_batches[Seq[Encoding.dna2n]](ctx)` to upload packed sequences and endpoints. The adapter owns two bounded pinned slots. Your application owns kernel execution and device reuse. See the [GPU lifecycle guide](docs/site/src/content/docs/device-batches.md) and [runnable example](examples/device_batches.mojo).

## Migrating to Mojo 1.3

| Previous type | Import from `blazeseq` |
| --- | --- |
| FastqParser | FastqReader |
| FastaParser | FastaReader |
| FaiParser | FaiReader |
| BedParser | BedReader |
| Gff3Parser | Gff3Reader |
| GtfParser | GtfReader |

Format modules now end in `.reader`. The byte-source trait is still `Reader`. Both FASTQ and FASTA drop `ParserConfig`. Use named compile-time flags such as `check_ascii=True`. FASTQ also accepts `check_quality` and `grow`. Pass size limits and the quality schema at runtime.

Use `with open_writer(destination) as writer` in place of the old `buffered_writer_for_*` constructors, `MemoryWriter` and `GZWriter`. Custom backends implement `write_once`. See the [writer guide](docs/site/src/content/docs/writing.md) for memory output, custom backends and error handling.

## Benchmarks

Throughput (file-based and in-memory) and comparison with needletail, seq_io, and kseq. See [benchmark/README.md](benchmark/README.md) for commands and details.

## Documentation

- [User guide](https://mosafi2.github.io/BlazeSeq/) and [API reference](https://mosafi2.github.io/BlazeSeq/api/blazeseq/)
- The site is generated with [Modo](https://mlange-42.github.io/modo/) (plain markdown from `mojo doc` output) and [Astro Starlight](https://starlight.astro.build/).
- [Runnable examples](examples/README.md) cover FASTQ reading, writing and GPU alignment.

## Limitations

- No multi-line FASTQ support — Records must fit four lines (standard Illumina/ONT format)
- No random seek within FASTQ/FASTA streams — sequence parsers are sequential; use `MemoryReader` for repeated scans. `.fai` index metadata is parsed separately with `FaiReader`.
- Python package is wheel-only (no source build of the extension on install)

## Testing

Run the test suite with pixi:

```bash
pixi run test
pixi run check-borrows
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
