from blazeseq import FastqReader, MemoryReader
from max.gpu.host import DeviceContext


def main() raises:
    with DeviceContext() as ctx:
        var reader = FastqReader(MemoryReader("@a\nC\n+\nI\n"))
        var batches = reader.device_batches(ctx)
        _ = reader.next_view()
        _ = batches.next_batch()
