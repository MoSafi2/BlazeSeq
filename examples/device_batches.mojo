"""Count valid 15-mers on the GPU. An N or a new read resets the run."""

from std.sys import argv

from max.gpu import global_idx
from max.gpu.host import DeviceContext

from blazeseq import Encoding, FastqReader, Seq

comptime Reads = Seq[Encoding.dna2n]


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
        count += Int64(run >= 15)
    counts[unsafe_offset=i] = count


def main() raises:
    var args = argv()
    if len(args) != 2:
        raise Error("Expected a FASTQ path")
    with DeviceContext() as ctx:
        var reader = FastqReader(String(args[1]))
        var batches = reader.device_batches[Reads](ctx)
        var total: Int64 = 0
        while case .some(batch) = batches.next_batch():
            var counts = ctx.enqueue_create_buffer[.int64](len(batch))
            ctx.enqueue_function[count_kmers](
                batch.view(),
                counts,
                grid_dim=(len(batch) + 127) // 128,
                block_dim=128,
            )
            with counts.map_to_host() as host:
                for i in range(len(batch)):
                    total += host[i]
        print(total, "valid 15-mers")
