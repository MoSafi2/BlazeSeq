from max.gpu.host import DeviceContext

from blazeseq import Encoding, Fastq, FastqReader, MemoryReader, Seq


def main() raises:
    with DeviceContext() as ctx:
        var reader = FastqReader(MemoryReader("@a\nA\n+\nI\n"))
        var batches = reader.device_batches[Fastq[Encoding.dna2]](ctx)
        while case .some(batch) = batches.next_batch():
            _ = batch.copy_columns_to_host[Seq[Encoding.dna2n]](ctx)
