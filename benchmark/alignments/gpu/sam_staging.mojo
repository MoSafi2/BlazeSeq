"""Compare SAM row text and sequence projection for a per-record GC count."""
from std.sys import argv
from std.time import perf_counter_ns
from max.gpu import global_idx
from max.gpu.host import DeviceContext, DeviceEvent, HostBuffer
from blazeseq import SamReader, SamBatch
from bam_workloads import reference, SAM_GC

comptime ROWS = 4096
comptime BYTES = 8 * 1024 * 1024


def gc[
    project: Bool
](
    data: ImmPointer[Byte, ImmUntrackedOrigin],
    offsets: ImmPointer[Int64, ImmUntrackedOrigin],
    count: Int64,
    output: MutPointer[UInt32, MutUntrackedOrigin],
    base: Int64,
):
    var i = global_idx.x
    if i >= Int(count):
        return
    var p = Int(offsets[unsafe_offset=i])
    var end = Int(offsets[unsafe_offset=i + 1])
    comptime if not project:
        var tabs = 0
        while p < end and tabs < 9:
            tabs += Int(data[unsafe_offset=p] == 9)
            p += 1
    var n = UInt32(0)
    while p < end:
        var c = data[unsafe_offset=p]
        if c == 9:
            break
        n += UInt32(c == 67 or c == 71 or c == 99 or c == 103)
        p += 1
    output[unsafe_offset=Int(base) + i] = n


struct Slot(Movable):
    var data: HostBuffer[.uint8]
    var offsets: HostBuffer[.int64]
    var done: DeviceEvent
    var busy: Bool

    def __init__(out self, ctx: DeviceContext) raises:
        self.data = ctx.enqueue_create_host_buffer[.uint8](BYTES)
        self.offsets = ctx.enqueue_create_host_buffer[.int64](ROWS + 1)
        self.done = ctx.create_event()
        self.busy = False

    def pack[project: Bool](mut self, batch: SamBatch) raises -> Int:
        if self.busy:
            self.done.synchronize()
            self.busy = False
        var data = self.data.as_span()
        var offsets = self.offsets.as_span()
        if batch.encoded_size() > len(data):
            raise Error("SAM benchmark slot too small")
        comptime if project:
            var size = 0
            offsets[0] = 0
            for i in range(len(batch)):
                var seq = batch[i].sequence()._bytes
                data[size : size + len(seq)].copy_from(seq)
                size += len(seq)
                offsets[i + 1] = Int64(size)
            return size
        else:
            batch.copy_encoded_into(data, offsets)
            return batch.encoded_size()


def cpu(path: String, batched: Bool, mut outbuf: List[UInt32]) raises:
    outbuf.clear()
    var reader = SamReader(path)
    if batched:
        var stream = reader^.batches(max_records=ROWS)
        while case .some(var batch) = stream.next_batch():
            for row in batch:
                outbuf.append(reference[SAM_GC](row))
    else:
        while case .some(row) = reader.next_view():
            outbuf.append(reference[SAM_GC](row))


def measure[
    project: Bool
](ctx: DeviceContext, path: String, expected: List[UInt32], trial: Int) raises:
    var slots = [Slot(ctx), Slot(ctx)]
    var data = ctx.enqueue_create_buffer[.uint8](BYTES)
    var offsets = ctx.enqueue_create_buffer[.int64](ROWS + 1)
    var result = ctx.enqueue_create_buffer[.uint32](len(expected))
    var host = ctx.enqueue_create_host_buffer[.uint32](len(expected))
    ctx.synchronize()
    var start = perf_counter_ns()
    var stream = SamReader(path).batches(max_records=ROWS)
    var pos = 0
    var turn = 0
    var uploaded = 0
    try:
        while case .some(var batch) = stream.next_batch():
            ref slot = slots[turn]
            var n = slot.pack[project](batch)
            var k = len(batch)
            if k > len(expected) - pos:
                raise Error("Extra rows")
            if n:
                ctx.enqueue_copy(
                    data.create_sub_buffer[.uint8](0, n),
                    slot.data.create_sub_buffer[.uint8](0, n),
                )
            ctx.enqueue_copy(
                offsets.create_sub_buffer[.int64](0, k + 1),
                slot.offsets.create_sub_buffer[.int64](0, k + 1),
            )
            ctx.stream().record_event(slot.done)
            slot.busy = True
            ctx.enqueue_function[gc[project]](
                data,
                offsets,
                Int64(k),
                result,
                Int64(pos),
                grid_dim=(k + 127) // 128,
                block_dim=128,
            )
            pos += k
            uploaded += n + 8 * (k + 1)
            turn = 1 - turn
        ctx.enqueue_copy(host, result)
    except err:
        ctx.synchronize()
        raise err^
    ctx.synchronize()
    var elapsed = perf_counter_ns() - start
    if pos != len(expected) or host.as_span() != expected[:]:
        raise Error("GPU result mismatch")
    if trial:
        print(
            "sequence" if project else "text",
            trial,
            pos,
            uploaded,
            elapsed,
            sep=",",
        )


def main() raises:
    var path = String(argv()[1])
    var expected = List[UInt32]()
    cpu(path, False, expected)
    var actual = List[UInt32](capacity=len(expected))
    print("mode,trial,records,uploaded_bytes,ns")
    with DeviceContext() as ctx:
        for trial in range(11):
            for j in range(4):
                var mode = (trial + j) % 4
                if mode < 2:
                    var start = perf_counter_ns()
                    cpu(path, mode == 1, actual)
                    var elapsed = perf_counter_ns() - start
                    if actual != expected:
                        raise Error("CPU mismatch")
                    if trial:
                        print(
                            "batches" if mode else "views",
                            trial,
                            len(actual),
                            0,
                            elapsed,
                            sep=",",
                        )
                elif mode == 2:
                    measure[False](ctx, path, expected, trial)
                else:
                    measure[True](ctx, path, expected, trial)
