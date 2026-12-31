<h1 align="center">
  <img src="assets/blazeseq.svg" width="72" height="88" alt=""><br>
  BlazeSeq
</h1>

<p align="center">
  <strong>Sequencing I/O for Mojo</strong><br>
  Stream FASTQ. Query BAM. Run your own GPU kernels.
</p>

<p align="center">
  <a href="https://prefix.dev/channels/mojo-forge/packages/blazeseq"><img alt="BlazeSeq on Mojo Forge" src="https://img.shields.io/badge/Mojo_Forge-blazeseq-ed501e"></a>
  <a href="https://github.com/MoSafi2/BlazeSeq/actions/workflows/run-tests.yml"><img alt="Mojo tests" src="https://github.com/MoSafi2/BlazeSeq/actions/workflows/run-tests.yml/badge.svg?branch=main"></a>
  <a href="LICENSE"><img alt="MIT license" src="https://img.shields.io/badge/license-MIT-317863"></a>
</p>

BlazeSeq lets you inspect a read without copying it, keep just the records
you need, or send whole batches of FASTQ and BAM data to the GPU.

## Install from Mojo Forge

If [Mojo Forge](https://prefix.dev/channels/mojo-forge/packages/blazeseq)
isn't in your Mojo workspace yet, add it first.

```bash
pixi workspace channel prepend https://prefix.dev/mojo-forge
```

Then install BlazeSeq.

```bash
pixi add blazeseq
```

<details>
<summary>Starting a new project or using an older version of Pixi?</summary>

With [Pixi](https://pixi.sh/) installed, create a workspace with the Modular
and conda-forge channels. Then run the two commands above.

```bash
pixi init -c https://conda.modular.com/max -c conda-forge reads-demo
cd reads-demo
```

If an existing workspace can't resolve Mojo or MAX, run
`pixi workspace channel add https://conda.modular.com/max` and retry the install.

On older Pixi versions, add Mojo Forge with
`pixi workspace channel add --prepend https://prefix.dev/mojo-forge`.

</details>

## Quick start

Save an example as `demo.mojo` and run `pixi run mojo run demo.mojo`.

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

## Supported formats

| Format | What you can do |
| --- | --- |
| [FASTQ](docs/fastq.md) | Read single or paired files, decode quality scores, write gzip output and upload selected columns to a GPU. |
| [FASTA and FAI](docs/fasta.md) | Read whole sequences, scan long contigs in chunks or inspect index entries. |
| [BED](docs/bed.md) | Read and write intervals, expand BED12 blocks and preserve extra columns. |
| [GFF3 and GTF](docs/gff3-gtf.md) | Read annotations and look up repeated attributes. |
| [SAM and BAM](docs/sam-bam.md) | Convert alignments, query BAI/CSI indexes, stream pileups and process native BAM batches on a GPU. |

## Documentation

- [Choose between views, records and batches](docs/README.md)
- [Write your first GPU kernel](docs/gpu.md)
- [Run the examples](examples/README.md) or [compare benchmarks](benchmark/README.md)
- [Install the Python FASTQ reader](python/README.md)
- [Contribute to BlazeSeq](docs/contributing.md)
