# Run a Mojo kernel on a batch of reads

The CPU opens the file and prepares batches. A Mojo kernel runs on the GPU
and reads a view of one batch. BlazeSeq supplies the data and its layout.
Your program chooses the computation, allocates space for results and decides
which results to bring back.

Use the [checkout setup](contributing.md#set-up-a-checkout) and a GPU supported by
your MAX installation. Run the examples from the repository root.
`pixi run check-gpu` checks compilation only. Running a kernel requires
a working device and driver.

## Compute read lengths

The [sample FASTQ](../tests/test_data/fastq_parser/example.fastq) has three
reads of 25 bases each. A CPU loop can get each length with `len(row)`
without transferring a byte. Use that result to check the first kernel.
The goal here is to learn how a read gets to a GPU thread.

Save this program as `lengths.mojo` and run `pixi run mojo run -I . lengths.mojo`.

```mojo
from max.gpu import global_idx
from max.gpu.host import DeviceContext

from blazeseq import Encoding, FastqReader, Seq

comptime Reads = Seq[Encoding.raw]

def lengths(reads: Reads.View, dst: MutPointer[Int64, MutUntrackedOrigin]):
    var i = global_idx.x
    if i < len(reads):
        dst[unsafe_offset=i] = Int64(len(reads[i]))

def main() raises:
    with DeviceContext() as ctx:
        var reader = FastqReader("tests/test_data/fastq_parser/example.fastq")
        var batches = reader.device_batches[Reads](ctx, max_records=4096)
        var total = 0
        while case .some(batch) = batches.next_batch():
            var n = len(batch)
            var dst = ctx.enqueue_create_buffer[.int64](n)
            ctx.enqueue_function[lengths](
                batch.view(), dst, grid_dim=(n + 127) // 128, block_dim=128
            )
            with dst.map_to_host() as host:
                for i in range(n):
                    if host[i] != 25:
                        raise Error("Unexpected read length")
                    total += Int(host[i])
        print(total)
```

The result is `75`. The length check is specific to this fixture. Remove
it or supply your own expected lengths when changing files.

### How a thread finds its read

`Reads` selects only the sequence column. The kernel receives a borrowed
view and a pointer to the output, one 64-bit integer per read. Each thread
gets a distinct `global_idx.x`. Thread 0 reads `reads[0]` and writes
`dst[0]`. No two threads update the same slot.

The host asks for blocks of 128 threads. Rounding the block count up
covers the last partial block. For three reads the GPU still launches
128 threads. The guard keeps the other 125 away from both buffers.
Always use the actual batch length, even when you set a maximum.

### When results are ready

`DeviceContext` queues the upload, allocation and launch in order.
Submitting the kernel can return while the GPU is still working.
`map_to_host()` makes the result available to the CPU before the loop
reads it. Keep the input batch and destination alive through that operation.
A view alone does not own the allocation.

If you only need a total for a large dataset, summing on the GPU and
returning one number per batch can reduce transfer volume. Measure before
adding a reduction. Small batches can spend more time on launches and
copies than on arithmetic.

## Choose where to upload

- **From a file.** Use `device_batches` to stream input. The adapter can
  stage another batch while the GPU consumes the preceding one. Keep
  calling `next_batch()` until clean EOF so a late failure is observed.
- **After CPU processing.** If you already have a nonempty `FastqBatch`,
  `var batch = cpu.to_device[Reads](ctx)` prepares the same input for
  `lengths`. This transfer waits for completion. See the
  [selective download example](../examples/fastq_columns.mojo).
- **From BAM.** A BAM device batch holds encoded records and offsets.
  Use [BAM field access](sam-bam.md#read-bam-fields-inside-a-kernel)
  in place of `Reads.View`. BGZF decompression runs on the CPU.

Use one context for the first implementation. Before reusing buffers on
another stream, establish ordering in both directions. The consumer must
wait for the upload, and the next upload must wait for the consumer.
See [FASTQ buffer reuse](fastq.md#ownership-and-ordering).

## Count valid 15-mers

In the [complete program](../examples/device_batches.mojo), each thread
walks one read. It tracks the number of consecutive known bases. Starting
at 15, every additional known base completes another overlapping window.
An N resets the count. Starting a new read also resets it.

```bash
pixi run mojo run -I . examples/device_batches.mojo tests/test_data/fastq_parser/example.fastq
```

Each sample read has 25 known bases, giving 25 − 15 + 1 = 11 windows.
Expect `33 valid 15-mers`. The kernel uses [DNA2N](fastq.md#packed-dna)
so it can distinguish N from A without downloading the sequence.

For a real workload, compare total time against the same CPU calculation,
including parsing, transfers and synchronization. See the
[benchmark walkthrough](contributing.md#benchmark-a-gpu-workload) and
[Mojo GPU examples](../examples/README.md).
