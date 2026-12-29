"""Upload a CPU batch and retrieve just its packed sequences."""

from std.sys import argv

from max.gpu.host import DeviceContext

from blazeseq import Both, Encoding, FastqReader, Seq


def main() raises:
    var args = argv()
    if len(args) != 2:
        raise Error("Expected a FASTQ path")
    var reader = FastqReader(String(args[1]))
    with DeviceContext() as ctx:
        while case .some(batch) = reader.next_batch():
            var device = batch.to_device[Both[Encoding.dna2n]](ctx)
            # If only sequences are needed after processing, leave qualities on the GPU.
            var seqs = device.copy_columns_to_host[Seq[Encoding.dna2n]](ctx)
            var bases = 0
            for i in range(len(seqs)):
                bases += len(seqs[i])
            print(len(seqs), "reads,", bases, "bases")
