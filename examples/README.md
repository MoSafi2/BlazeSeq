# BlazeSeq examples

Run these commands from the repository root after `pixi install`. The
included FASTQ fixture has three records and 75 bases in total.

```bash
sample=tests/test_data/fastq_parser/example.fastq
pixi run mojo run -I . examples/checked_fastq.mojo "$sample"
pixi run mojo run -I . examples/biofast_example.mojo "$sample"
```

[checked_fastq.mojo](checked_fastq.mojo) prints IDs and lengths.
[biofast_example.mojo](biofast_example.mojo) prints `3 75`.
Both accept plain or gzip input and propagate late parse errors.

[fastq_batches.mojo](fastq_batches.mojo) uses a checked batch cursor.
Index the first row with `batch[0]` and borrow all rows with `for row in batch`.

```bash
pixi run mojo run -I . examples/fastq_batches.mojo "$sample"
```

## Choose a storage lifetime

Run [example_parser.mojo](example_parser.mojo) with one mode per invocation.
Each mode should print `3 reads and 75 bases` for the supplied file.

```bash
pixi run mojo run -I . examples/example_parser.mojo "$sample" views
pixi run mojo run -I . examples/example_parser.mojo "$sample" records
pixi run mojo run -I . examples/example_parser.mojo "$sample" batches
```

Use a view when the current record is enough. An owned record can outlive
the reader. For columnar processing, reuse one batch with `read_into`.
The example reserves room for 256 records initially and reads up to
4,096 at a time. The last batch can be smaller.

## Write SAM and BAM

[example_alignment_writer.mojo](example_alignment_writer.mojo) builds a SAM record in memory without arguments. Give it a BAM path and a new destination to keep mapped reads.

```bash
pixi run mojo run -I . examples/example_alignment_writer.mojo
pixi run mojo run -I . examples/example_alignment_writer.mojo tests/test_data/alignment/reads.bam mapped.sam.bgz
```

## Count primary mapped alignments

[checked_alignments.mojo](checked_alignments.mojo) uses the same filter for
both formats. Each command prints `Alignments 3 primary mapped 1`.

```bash
pixi run mojo run -I . examples/checked_alignments.mojo sam tests/test_data/alignment/reads.sam.gz
pixi run mojo run -I . examples/checked_alignments.mojo bam tests/test_data/alignment/reads.bam
```

## Compute coverage and pileup from BAM

The [BAM GPU example](bam_gpu_pileup/README.md) aggregates a reference
interval across device batches. Start with depth, then add nucleotide,
strand, deletion and quality counts.

```bash
bam=tests/test_data/alignment/reads.bam
pixi run mojo run -I . examples/bam_gpu_pileup/main.mojo "$bam" chr1 1 5 --check
pixi run mojo run -I . examples/bam_gpu_pileup/main.mojo "$bam" chr1 1 5 --pileup --check
```

## Write FASTQ

[example_fastq_writer.mojo](example_fastq_writer.mojo) with no arguments
writes one record to memory and prints it. Pass two paths to stream records
to a new file. The program refuses an existing output path. The library's
`open_writer(path)` itself opens the file for truncation.

```bash
pixi run mojo run -I . examples/example_fastq_writer.mojo
pixi run mojo run -I . examples/example_fastq_writer.mojo "$sample" copy.fastq.gz
pixi run mojo run -I . examples/example_fastq_writer.mojo copy.fastq.gz copy.fastq
```

This reserializes records with a bare `+` line and LF endings. A read
failure can leave a valid file containing only the completed records.
Check the exit status before using the output.

## GPU examples

Start with [counting 15-mers](device_batches.mojo). The kernel gets one
packed read with `reads[i]`. Each N restarts the count. The fixture has 33
valid occurrences across three reads. Then try [selective readback](fastq_columns.mojo)
to upload a CPU batch and retrieve just its sequences. Both examples
require a compatible GPU and uppercase ACGTN input.

```bash
pixi run mojo run -I . examples/device_batches.mojo "$sample"
pixi run mojo run -I . examples/fastq_columns.mojo "$sample"
```

The [alignment example](nw_gpu/README.md) reads packed sequences directly
in a GPU kernel and checks every score against the original FASTQ.
Its [benchmark](../benchmark/nw_gpu/README.md) reports overall and
alignment-only speedups against a multicore CPU.

```bash
pixi run mojo run -I . examples/nw_gpu/main.mojo tests/test_data/fastq_parser/example.fastq
```

The [minimizer example](minimizers_gpu/README.md) extracts compact sketches
from synthetic short and variable-length reads. Its [benchmark](../benchmark/minimizers/README.md)
compares two GPU strategies with single-thread and multicore CPU extraction.

Use `pixi run check-gpu` to cross-compile the GPU examples, benchmarks and tests without a GPU.
