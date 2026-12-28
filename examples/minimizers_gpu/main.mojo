"""Count minimizer positions per read using windows of ten canonical 15-mers."""

from std.sys import argv

from max.gpu import global_idx
from max.gpu.host import DeviceContext

from blazeseq import Encoding, FastqReader, PackedDnaView, Seq

comptime Reads = Seq[Encoding.dna2n]
comptime K = 15
comptime W = 10


def kmer_hash(seq: PackedDnaView[Encoding.dna2n, _], start: Int) -> UInt64:
    """Rank a 15-mer and its reverse complement identically."""
    var forward: UInt64 = 0
    var reverse: UInt64 = 0
    for j in range(K):
        var base = UInt64(seq.code(start + j))
        forward = forward * 4 + base
        reverse |= (3 - base) << UInt64(2 * j)

    # SplitMix64 finalizer
    var x = min(forward, reverse)
    var z = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9
    z = (z ^ (z >> 27)) * 0x94D049BB133111EB
    return z ^ (z >> 31)


def count_minimizers(
    reads: Reads.View, counts: MutPointer[Int64, MutUntrackedOrigin]
):
    var i = global_idx.x
    if i >= len(reads):
        return
    var seq = reads[i]
    var hashes = Array[UInt64, W](fill=0)
    var run = 0
    var last = -1
    var count: Int64 = 0
    for end in range(len(seq)):
        run = 0 if seq.is_unknown(end) else run + 1
        if run < K:
            continue

        var start = end + 1 - K
        hashes[start % W] = kmer_hash(seq, start)

        # Select the rightmost minimum and count each selected position once.
        if run >= K + W - 1:
            var best = start
            for pos in range(start - 1, start - W, -1):
                if hashes[pos % W] < hashes[best % W]:
                    best = pos
            count += Int64(best != last)
            last = best
    counts[unsafe_offset=i] = count


def main() raises:
    var args = argv()
    if len(args) != 2:
        raise Error("Expected one FASTQ path")
    with DeviceContext() as ctx:
        var reader = FastqReader(String(args[1]))
        var batches = reader.device_batches[Reads](ctx)
        while case .some(batch) = batches.next_batch():
            var counts = ctx.enqueue_create_buffer[.int64](len(batch))
            ctx.enqueue_function[count_minimizers](
                batch.view(),
                counts,
                grid_dim=(len(batch) + 127) // 128,
                block_dim=128,
            )
            with counts.map_to_host() as host:
                for i in range(len(batch)):
                    print(host[i])
