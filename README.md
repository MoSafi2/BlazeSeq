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

## Install from Mojo Forge

Create a project with [Pixi](https://pixi.sh/) and install
[BlazeSeq](https://prefix.dev/channels/mojo-forge/packages/blazeseq) from
Mojo Forge. Pixi resolves Mojo, MAX and the compression libraries on
Linux (x86-64 or ARM64) and macOS (Apple silicon).

```bash
pixi init -c https://conda.modular.com/max -c https://forge.mojolang.org -c conda-forge reads-demo
cd reads-demo
pixi add blazeseq
```

In an existing Pixi project, add any missing channels first.

```bash
pixi workspace channel add https://conda.modular.com/max https://forge.mojolang.org conda-forge
pixi add blazeseq
```

For the Python FASTQ reader, see the [wheel instructions](python/README.md).

## Quick start

Save any example below as `demo.mojo` and run `pixi run mojo run demo.mojo`.
Only the GPU example needs a GPU.

### Count bases on the CPU

```mojo
from blazeseq import FastqReader, MemoryReader

def main() raises:
    var reader = FastqReader(MemoryReader("@r1\nACGT\n+\nIIII\n"))
    var bases = 0
    while case .some(row) = reader.next_view():
        bases += len(row)
    print(bases)
```

The result is `4`. To read a file, use `FastqReader("reads.fastq.gz")`.
Each view borrows the reader’s storage until the next read.
`next_view()` raises on failure and returns an empty optional at EOF.

### Send sequences to a GPU

```mojo
from max.gpu.host import DeviceContext
from blazeseq import Encoding, FastqReader, MemoryReader, Seq

def main() raises:
    with DeviceContext() as ctx:
        var reader = FastqReader(MemoryReader("@r1\nACGT\n+\nIIII\n"))
        var batches = reader.device_batches[Seq[Encoding.dna2n]](ctx)
        while case .some(batch) = batches.next_batch():
            print("Reads:", len(batch))
        ctx.synchronize()
```

This prints `Reads: 1` and uploads only the packed sequence column.
The count comes from host metadata. The [GPU guide](docs/gpu.md) shows how a kernel uses
`batch.view()` to compute on the device.

### Filter alignments

```mojo
from blazeseq import MemoryReader, SamReader

def main() raises:
    var sam = "@SQ\tSN:chr1\tLN:100\nr1\t0\tchr1\t1\t60\t2M\t*\t0\t0\tAC\tII\n"
    var reader = SamReader(MemoryReader(sam))
    while case .some(row) = reader.next_view():
        if not row.flags().is_unmapped():
            print(row.qname(), row.start())
```

The sample prints `r1 0`. For binary input, use `BamReader("reads.bam")`.
[The alignment example](examples/checked_alignments.mojo) shares a
filter across both readers.

## Documentation

- [Choose an API](docs/README.md) by format, ownership and batch support.
- [Run examples](examples/README.md) or [compare workloads](benchmark/README.md).
- [Contribute](docs/contributing.md), run tests and benchmarks, or generate the local API reference.

[MIT license](LICENSE)
