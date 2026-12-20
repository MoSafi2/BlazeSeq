"""Upload only packed sequences and endpoints, then read the live words back.

    pixi run mojo run -I . examples/device_batches.mojo reads.fastq
"""

from std.sys import argv
from max.gpu.host import DeviceContext
from blazeseq import FastqReader, Seq, Encoding, PackedDnaView


def main() raises:
    var args = argv()
    if len(args) != 2:
        raise Error("Expected a FASTQ path")
    with DeviceContext() as ctx:
        var reader = FastqReader(String(args[1]))
        var batches = reader.device_batches[Seq[Encoding.dna2n]](ctx)
        var reads = 0
        var bases = 0
        while case .some(batch) = batches.next_batch():
            # Caller work on ctx.stream() follows the upload. A real application
            # can enqueue its own kernel here instead of downloading the words.
            var words = ctx.enqueue_create_host_buffer[.uint32](
                len(batch.sequence_buffer)
            )
            ctx.enqueue_copy(words, batch.sequence_buffer)
            ctx.synchronize()
            var sequence = PackedDnaView[Encoding.dna2n, _](
                words.as_span(), Int(batch.seq_len)
            )
            reads += batch.num_records
            bases += len(sequence)
        print(reads, "reads and", bases, "bases")
