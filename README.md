# BlazeSeq

[![Mojo tests](https://github.com/MoSafi2/BlazeSeq/actions/workflows/run-tests.yml/badge.svg?branch=main)](https://github.com/MoSafi2/BlazeSeq/actions/workflows/run-tests.yml)

BlazeSeq is a streaming bioinformatics I/O library for Mojo. Inspect records
without copying them, keep selected reads in owned storage, or pass FASTQ
and BAM batches to your own GPU kernels.

| Input | Operations |
| --- | --- |
| [FASTQ](docs/fastq.md) | Single and paired reads, quality decoding, gzip, writing and GPU batches |
| [FASTA and FAI](docs/fasta.md) | Whole sequences, bounded chunks and index entries |
| [BED](docs/bed.md), [GFF3 and GTF](docs/gff3-gtf.md) | Intervals, blocks and feature attributes |
| [SAM and BAM](docs/sam-bam.md) | Reading, writing, conversion, BAI/CSI queries, pileup and BAM GPU batches |

## Quick start

Install [Pixi](https://pixi.sh/). The checkout supplies Mojo 1.3 or later,
MAX 26.8 or later and the native dependencies. CPU examples run without a GPU.
For the Python FASTQ reader, see the [wheel instructions](python/README.md).

```bash
git clone https://github.com/MoSafi2/BlazeSeq.git
cd BlazeSeq
pixi install
pixi run mojo run -I . examples/checked_fastq.mojo tests/test_data/fastq_parser/example.fastq
```

The command prints three read identifiers, each followed by `25`. The examples
below use the same checkout. Save a block as `demo.mojo` and run
`pixi run mojo run -I . demo.mojo`.

### Count bases on the CPU

```mojo
from blazeseq import FastqReader

def main() raises:
    var reader = FastqReader("tests/test_data/fastq_parser/example.fastq")
    var bases = 0
    while case .some(row) = reader.next_view():
        bases += len(row)
    print(bases)
```

The result is `75`. Each view borrows the reader's storage until the next
read. `next_view()` raises on failure and returns an empty optional at EOF.

### Send sequences to a GPU

```mojo
from max.gpu.host import DeviceContext
from blazeseq import Encoding, FastqReader, Seq

def main() raises:
    with DeviceContext() as ctx:
        var reader = FastqReader("tests/test_data/fastq_parser/example.fastq")
        var batches = reader.device_batches[Seq[Encoding.dna2n]](ctx)
        while case .some(batch) = batches.next_batch():
            print(len(batch), "reads")
        ctx.synchronize()
```

This uploads packed sequences without names or qualities. The count comes
from host metadata. The [GPU guide](docs/gpu.md) shows how a kernel uses
`batch.view()` to compute on the device.

### Filter alignments

```mojo
from blazeseq import BamReader

def main() raises:
    var reader = BamReader("tests/test_data/alignment/reads.bam")
    while case .some(row) = reader.next_view():
        if not row.flags().is_unmapped():
            print(row.qname(), row.start())
```

The sample prints `pair1 0`. Use `SamReader` for SAM input.
[The alignment example](examples/checked_alignments.mojo) shares a
filter across both readers.

## Documentation

- [Choose an API](docs/README.md) by format, ownership and batch support.
- [Run examples](examples/README.md) or [compare workloads](benchmark/README.md).
- [Contribute](docs/contributing.md), run tests and benchmarks, or generate the local API reference.

[MIT license](LICENSE)
