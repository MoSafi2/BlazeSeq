from blazeseq import FastqReader
from max.gpu.host import DeviceContext

def main() raises:
    with DeviceContext() as ctx:
        var reader = FastqReader("reads.fastq")
        var batches = reader.device_batches(ctx, max_records=1024)
        var first = batches.next_batch()
        if first:
            var dst = first.take()
            print(len(dst.copy_to_host(ctx)))
            while batches.read_into(dst):
                print(len(dst.copy_to_host(ctx)))
