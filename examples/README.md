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

## GPU transfer

Compute [per-read GC content](gc_content.mojo) from raw sequences on a GPU. Run `python3 docs/check_examples.py --gpu` to check the results on two small inputs.

Upload packed sequences and logical endpoints using the [device batch example](device_batches.mojo). The example requires a compatible GPU and uppercase ACGTN input.

```bash
pixi run mojo run -I . examples/device_batches.mojo tests/test_data/fastq_parser/example.fastq
```

The [alignment example](nw_gpu/README.md) reads packed sequences directly
in a GPU kernel and checks every score against the original FASTQ.

```bash
pixi run mojo run -I . examples/nw_gpu/main.mojo tests/test_data/fastq_parser/example.fastq
```

Use `pixi run check-gpu` to cross-compile both examples without a GPU.

## Other formats and workflows

Run [checked_readers.mojo](checked_readers.mojo) without arguments for FASTQ, BED, FAI, GFF3, GTF and FASTA examples using in-memory inputs.

```bash
pixi run mojo run -I . examples/checked_readers.mojo
pixi run mojo run -I . examples/batches.mojo "$sample"
pixi run mojo run -I . examples/paired.mojo "$sample" "$sample"
pixi run mojo run -I . examples/filter_fastq.mojo "$sample" kept.fastq.gz
```

The pair example uses the same fixture twice to demonstrate matching counts. Use separate mate paths for real data. The filter keeps reads of at least 20 bases and requires a new output path.

With a matching [Python wheel](../python/README.md), pass a FASTQ path to [read_fastq.py](read_fastq.py) or [batches.py](batches.py).
