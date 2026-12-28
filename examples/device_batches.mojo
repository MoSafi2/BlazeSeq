"""Count valid 15-mers on the GPU. An N or a new read resets the run."""

from std.sys import argv

from max.gpu import global_idx
from max.gpu.host import DeviceContext

from blazeseq import Encoding, FastqReader, Seq

comptime Reads = Seq[Encoding.dna2n]
comptime BATCH_SIZE = 4096


def count_kmers(
    reads: Reads.View, counts: MutPointer[Int64, MutUntrackedOrigin]
):
    var i = global_idx.x
    if i >= len(reads):
        return
    var seq = reads[i]
    var run = 0
    var count: Int64 = 0
    for j in range(len(seq)):
        run = 0 if seq.is_unknown(j) else run + 1
        if run >= 15:
            count += 1
    counts[unsafe_offset=i] = count


def main() raises:
    var args = argv()
    if len(args) != 2:
        raise Error("Expected a FASTQ path")
    with DeviceContext() as ctx:
        var reader = FastqReader(String(args[1]), batch_size=BATCH_SIZE)
        var batches = reader.device_batches[Reads](ctx)
        var counts = ctx.enqueue_create_buffer[.int64](BATCH_SIZE)
        var host = ctx.enqueue_create_host_buffer[.int64](BATCH_SIZE)
        var total: Int64 = 0
        while case .some(batch) = batches.next_batch():
            var n = len(batch)
            ctx.enqueue_function[count_kmers](
                batch.view(), counts, grid_dim=(n + 127) // 128, block_dim=128
            )
            # Only the results travel back. The last batch can be short.
            ctx.enqueue_copy(
                host.create_sub_buffer[.int64](0, n),
                counts.create_sub_buffer[.int64](0, n),
            )
            ctx.synchronize()
            for i in range(n):
                total += host[i]
        print(total, "valid 15-mers")
