"""Score each read against a fixed reference with Needleman–Wunsch."""

from std.sys import argv

from max.gpu import global_idx
from max.gpu.host import DeviceContext

from blazeseq import Encoding, FastqReader, Seq

comptime Reads = Seq[Encoding.dna2n]
comptime REFERENCE = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT"


def score_reads(
    reads: Reads.View, scores: MutPointer[Int32, MutUntrackedOrigin]
):
    var i = global_idx.x
    if i >= len(reads):
        return
    var query = reads[i]
    var reference = REFERENCE.as_bytes()
    comptime n = REFERENCE.byte_length()
    var row = Array[Int32, n + 1](fill=0)
    for j in range(n + 1):
        row[j] = -Int32(j)

    # Keep one row of the matrix. Save the diagonal before replacing a cell.
    for k in range(len(query)):
        var base = query[k]
        var diagonal = row[0]
        row[0] = -Int32(k + 1)
        for j in range(1, n + 1):
            var above = row[j]
            var delta = Int32(1) if base == reference[j - 1] else Int32(-1)
            row[j] = max(diagonal + delta, max(above, row[j - 1]) - 1)
            diagonal = above
    scores[unsafe_offset=i] = row[n]


def main() raises:
    var args = argv()
    if len(args) != 2:
        raise Error("Expected one FASTQ path")
    with DeviceContext() as ctx:
        var reader = FastqReader(String(args[1]))
        var batches = reader.device_batches[Reads](ctx)
        while case .some(batch) = batches.next_batch():
            var scores = ctx.enqueue_create_buffer[.int32](len(batch))
            ctx.enqueue_function[score_reads](
                batch.view(),
                scores,
                grid_dim=(len(batch) + 127) // 128,
                block_dim=128,
            )
            with scores.map_to_host() as host:
                for i in range(len(batch)):
                    print(host[i])
