from std.sys import argv
from max.gpu import global_idx
from max.gpu.host import DeviceContext
from blazeseq import Encoding, FastqReader, Seq


def gc_kernel(
    bases: ImmPointer[Byte, ImmUntrackedOrigin],
    ends: ImmPointer[Int64, ImmUntrackedOrigin],
    count: Int32,
    result: MutPointer[Float64, MutUntrackedOrigin],
):
    var i = global_idx.x
    if i >= Int(count):
        return
    var start = Int(ends[unsafe_offset=i - 1]) if i else 0
    var stop = Int(ends[unsafe_offset=i])
    var gc = 0
    for j in range(start, stop):
        var base = bases[unsafe_offset=j]
        if base == 67 or base == 71 or base == 99 or base == 103:
            gc += 1
    result[unsafe_offset=i] = (
        100.0 * Float64(gc) / Float64(stop - start) if stop > start else -1.0
    )


def main() raises:
    var args = argv()
    if len(args) != 2:
        raise Error("Expected one FASTQ path")
    with DeviceContext() as ctx:
        var reader = FastqReader(String(args[1]))
        var batches = reader.device_batches[Seq[Encoding.raw]](ctx, max_records=2)
        while case .some(batch) = batches.next_batch():
            var n = batch.num_records
            var result = ctx.enqueue_create_buffer[.float64](n)
            var host = ctx.enqueue_create_host_buffer[.float64](n)
            ctx.enqueue_function[gc_kernel](
                batch.sequence_buffer,
                batch.ends,
                Int32(n),
                result,
                grid_dim=(n + 127) // 128,
                block_dim=128,
            )
            ctx.enqueue_copy(host, result)
            ctx.synchronize()
            for i in range(n):
                print(host[i])
