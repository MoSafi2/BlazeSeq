"""Research-only SAM/BAM staging layouts. Every timed run returns one value per input row."""
from std.sys import argv
from std.time import perf_counter_ns
from max.gpu import global_idx
from max.gpu.host import DeviceContext, DeviceBuffer, HostBuffer, DeviceEvent
from blazeseq import BamReader, BamView, SamReader, SamView

from bam_workloads import FILTER, GC, SAM_GC, keep, reference

comptime CAP = 16 * 1024 * 1024
comptime ROWS = 65536


@inline(.always)
def word(data: Span[Byte, _], p: Int) -> Int:
    return (
        Int(data[p])
        | (Int(data[p + 1]) << 8)
        | (Int(data[p + 2]) << 16)
        | (Int(data[p + 3]) << 24)
    )


@inline(.always)
def store[o: MutOrigin](data: Span[Byte, o], p: Int, x: Int):
    comptime for j in range(4):
        data[p + j] = Byte(x >> (8 * j))


@inline(.always)
def is_gc(x: Byte) -> UInt32:
    return UInt32(x == 2 or x == 4)


@inline(.always)
def eval_row[task: Int, raw: Bool](data: Span[Byte, _], i: Int) -> UInt32:
    comptime if task == FILTER:
        comptime if raw:
            var p = word(data, 4 * i)
            return keep(
                Int(data[p + 14]) + (Int(data[p + 15]) << 8), Int(data[p + 9])
            )
        else:
            return keep(
                Int(data[3 * i]) + (Int(data[3 * i + 1]) << 8),
                Int(data[3 * i + 2]),
            )
    else:
        var p = word(data, 8 * i)
        var n = word(data, 8 * i + 4)
        var total = UInt32(0)
        comptime if task == GC:
            for j in range(n // 2):
                var x = data[p + j]
                total += is_gc(x >> 4) + is_gc(x & 15)
            if n & 1:
                total += is_gc(data[p + n // 2] >> 4)
        elif task == SAM_GC:
            for j in range(n):
                var base = data[p + j] & 223
                total += UInt32(base == 67 or base == 71)
        else:
            for j in range(n):
                var op = word(data, p + 4 * j)
                var k = op & 15
                if k == 0 or k == 7 or k == 8:
                    total += UInt32(op >> 4)
        return total


def compute[
    task: Int, raw: Bool
](
    data: ImmPointer[Byte, ImmUntrackedOrigin],
    outp: MutPointer[UInt32, MutUntrackedOrigin],
    n: Int32,
    size: Int32,
):
    var i = global_idx.x
    if i < Int(n):
        var src = Span(unsafe_ptr=data, length=Int(size))
        outp[unsafe_offset=i] = eval_row[task, raw](src, i)


def cpu[
    task: Int
](
    path: String, workers: Int, limit: Int, mut results: List[UInt32]
) raises -> Int:
    results.clear()
    var start = perf_counter_ns()
    var reader = BamReader(path, workers=workers)
    while len(results) < limit:
        guard case .some(row) = reader.next_view() else:
            break
        results.append(reference[task](row))
    return Int(perf_counter_ns() - start)


def sam_cpu[
    task: Int
](
    path: String, workers: Int, limit: Int, mut results: List[UInt32]
) raises -> Int:
    results.clear()
    var start = perf_counter_ns()
    var reader = SamReader(path)
    while len(results) < limit:
        guard case .some(row) = reader.next_view() else:
            break
        results.append(reference[task](row))
    return Int(perf_counter_ns() - start)


@fieldwise_init
struct Stats(Movable):
    var bytes: Int
    var batches: Int
    var upload: Int
    var compute_ns: Int
    var download: Int


struct Slot(Movable):
    var host: HostBuffer[DType.uint8]
    var gpu: DeviceBuffer[DType.uint8]
    var device_result: DeviceBuffer[DType.uint32]
    var result: HostBuffer[DType.uint32]
    var event: DeviceEvent
    var pending: Int
    var first: Int

    def __init__(out self, ctx: DeviceContext) raises:
        self.host = ctx.enqueue_create_host_buffer[.uint8](CAP)
        self.gpu = ctx.enqueue_create_buffer[.uint8](CAP)
        self.device_result = ctx.enqueue_create_buffer[.uint32](ROWS)
        self.result = ctx.enqueue_create_host_buffer[.uint32](ROWS)
        self.event = ctx.create_event()
        self.pending = 0
        self.first = 0

    def retire(mut self, mut values: List[UInt32]) raises:
        if self.pending:
            self.event.synchronize()
            values[self.first : self.first + self.pending].copy_from(
                self.result.as_span()[: self.pending]
            )
            self.pending = 0

    def dispatch[
        task: Int, raw: Bool
    ](
        mut self,
        ctx: DeviceContext,
        size: Int,
        n: Int,
        first: Int,
        profile: Bool,
        mut stats: Stats,
        depth: Int,
        mut output: List[UInt32],
    ) raises:
        if depth:
            self.send[task, raw](ctx, size, n, first, profile, stats)
        else:
            var data = self.host.as_span()[:size]
            var start = perf_counter_ns()
            for i in range(n):
                output[first + i] = eval_row[task, raw](data, i)
            stats.compute_ns += Int(perf_counter_ns() - start)
            stats.batches += 1

    def send[
        task: Int, raw: Bool
    ](
        mut self,
        ctx: DeviceContext,
        size: Int,
        n: Int,
        first: Int,
        profile: Bool,
        mut stats: Stats,
    ) raises:
        var start = perf_counter_ns()
        ctx.enqueue_copy(
            self.gpu.create_sub_buffer[.uint8](0, size),
            self.host.create_sub_buffer[.uint8](0, size),
        )
        if profile:
            ctx.synchronize()
            stats.upload += Int(perf_counter_ns() - start)
            start = perf_counter_ns()
        ctx.enqueue_function[compute[task, raw]](
            self.gpu,
            self.device_result,
            Int32(n),
            Int32(size),
            grid_dim=(n + 255) // 256,
            block_dim=256,
        )
        if profile:
            ctx.synchronize()
            stats.compute_ns += Int(perf_counter_ns() - start)
            start = perf_counter_ns()
        ctx.enqueue_copy(
            self.result.create_sub_buffer[.uint32](0, n),
            self.device_result.create_sub_buffer[.uint32](0, n),
        )
        ctx.stream().record_event(self.event)
        if profile:
            ctx.synchronize()
            stats.download += Int(perf_counter_ns() - start)
        self.pending = n
        self.first = first
        stats.bytes += size
        stats.batches += 1


def pack[
    task: Int, raw: Bool, o: MutOrigin
](r: SamView, dst: Span[Byte, o], i: Int, pos: Int) raises -> Int:
    var bases = r._layout.bases
    store(dst, 8 * i, pos + (bases.start if raw else 0))
    store(dst, 8 * i + 4, bases.end - bases.start)
    var data = r._data if raw else bases.get(r._data)
    if pos + len(data) > len(dst):
        raise Error("Record exceeds the staging capacity")
    dst[pos : pos + len(data)].copy_from(data)
    return pos + len(data)


def pack[
    task: Int, raw: Bool, o: MutOrigin
](r: BamView, dst: Span[Byte, o], i: Int, pos: Int) raises -> Int:
    var begin = 0
    var end = len(r._data)
    comptime if task == FILTER:
        comptime if not raw:
            dst[3 * i] = r._data[14]
            dst[3 * i + 1] = r._data[15]
            dst[3 * i + 2] = r._data[9]
            return pos
        else:
            store(dst, 4 * i, pos)
    else:
        var n: Int
        comptime if task == GC:
            begin = Int(r._layout.seq)
            end = Int(r._layout.qual)
            n = r.sequence_length()
        else:
            # Resolve the optional long-CIGAR escape and check operations on host.
            var bounds = r._layout.logical_cigar[False](r._data)
            begin = bounds.start
            end = bounds.end
            n = len(r.cigar().checked())
        store(dst, 8 * i, pos + (begin if raw else 0))
        store(dst, 8 * i + 4, n)
        comptime if raw:
            begin = 0
            end = len(r._data)
    if pos + end - begin > len(dst):
        raise Error("Record exceeds the staging capacity")
    dst[pos : pos + end - begin].copy_from(r._data[begin:end])
    return pos + end - begin


def pipeline[
    task: Int, raw: Bool
](
    ctx: DeviceContext,
    path: String,
    workers: Int,
    batch: Int,
    mut slots: List[Slot],
    depth: Int,
    profile: Bool,
    mut output: List[UInt32],
    mut stats: Stats,
) raises -> Int:
    var t = perf_counter_ns()
    var reader = BamReader(path, workers=workers)
    var first = 0
    var s = 0
    while first < len(output):
        ref slot = slots[s]
        slot.retire(output)
        var n = min(batch, len(output) - first)
        comptime width = (4 if raw else 3) if task == FILTER else 8
        var pos = width * n
        var used = 0
        while used < n:
            guard case .some(row) = reader.next_view() else:
                raise Error("Input shrank")
            # A full body is an upper bound even for a projected payload.
            if pos + len(row._data) > CAP and used:
                # The borrowed row cannot be put back. Deliver the current batch
                # and continue with this row in the next slot.
                slot.dispatch[task, raw](
                    ctx, pos, used, first, profile, stats, depth, output
                )
                first += used
                slot.retire(output)
                n -= used
                pos = width * n
                used = 0
            pos = pack[task, raw](row, slot.host.as_span(), used, pos)
            used += 1
        slot.dispatch[task, raw](
            ctx, pos, used, first, profile, stats, depth, output
        )
        first += used
        s = (s + 1) % max(1, depth)
    for j in range(depth):
        slots[j].retire(output)
    return Int(perf_counter_ns() - t)


def sam_pipeline[
    task: Int, raw: Bool
](
    ctx: DeviceContext,
    path: String,
    workers: Int,
    batch: Int,
    mut slots: List[Slot],
    depth: Int,
    profile: Bool,
    mut output: List[UInt32],
    mut stats: Stats,
) raises -> Int:
    var t = perf_counter_ns()
    var reader = SamReader(path)
    var first = 0
    var s = 0
    while first < len(output):
        ref slot = slots[s]
        slot.retire(output)
        var n = min(batch, len(output) - first)
        comptime width = (4 if raw else 3) if task == FILTER else 8
        var pos = width * n
        var used = 0
        while used < n:
            guard case .some(row) = reader.next_view() else:
                raise Error("Input shrank")
            # A full body is an upper bound even for a projected payload.
            if pos + len(row._data) > CAP and used:
                # The borrowed row cannot be put back. Deliver the current batch
                # and continue with this row in the next slot.
                slot.dispatch[task, raw](
                    ctx, pos, used, first, profile, stats, depth, output
                )
                first += used
                slot.retire(output)
                n -= used
                pos = width * n
                used = 0
            pos = pack[task, raw](row, slot.host.as_span(), used, pos)
            used += 1
        slot.dispatch[task, raw](
            ctx, pos, used, first, profile, stats, depth, output
        )
        first += used
        s = (s + 1) % max(1, depth)
    for j in range(depth):
        slots[j].retire(output)
    return Int(perf_counter_ns() - t)


def experiment[
    task: Int
](
    ctx: DeviceContext,
    path: String,
    workers: Int,
    limit: Int,
    batch: Int,
    trials: Int,
    mut slots: List[Slot],
) raises:
    var expected = List[UInt32]()
    comptime baseline = sam_cpu[task] if task == SAM_GC else cpu[task]
    _ = baseline(path, workers, limit, expected)
    var actual = List[UInt32](length=len(expected), fill=0)
    var cpu_output = List[UInt32](capacity=len(expected))
    for trial in range(trials + 1):
        var duration = baseline(path, workers, limit, cpu_output)
        if not len(expected):
            raise Error("Empty input")
        if cpu_output != expected:
            raise Error("CPU results changed")
        if trial:
            print(
                task,
                "cpu",
                workers,
                batch,
                trial,
                len(expected),
                0,
                0,
                duration,
                0,
                0,
                0,
                sep=",",
            )
        comptime for layout in range(2):
            comptime raw = layout == 1
            for variant in range(4):
                var depth = min(variant, 2)
                if variant == 3:
                    depth = 1
                var stats = Stats(0, 0, 0, 0, 0)
                try:
                    comptime execute = sam_pipeline[
                        task, raw
                    ] if task == SAM_GC else pipeline[task, raw]
                    duration = execute(
                        ctx,
                        path,
                        workers,
                        batch,
                        slots,
                        depth,
                        variant == 3,
                        actual,
                        stats,
                    )
                except e:
                    ctx.synchronize()
                    raise e^
                if actual != expected:
                    raise Error("GPU results differ from CPU")
                if trial:
                    var mode = String("raw" if raw else "projected") + String(
                        ["_cpu", "_single", "_double", "_profile"][variant]
                    )
                    print(
                        task,
                        mode,
                        workers,
                        batch,
                        trial,
                        len(expected),
                        stats.bytes,
                        stats.batches,
                        duration,
                        stats.upload,
                        stats.compute_ns,
                        stats.download,
                        sep=",",
                    )


def main() raises:
    var a = argv()
    if len(a) != 6:
        raise Error("path workers max_records batch_rows trials")
    var path = String(a[1])
    var w = Int(String(a[2]))
    var limit = Int(String(a[3]))
    var batch = Int(String(a[4]))
    var trials = Int(String(a[5]))
    if w < 1 or limit < 1 or batch < 1 or batch > ROWS or trials < 1:
        raise Error("Invalid experiment dimensions")
    with DeviceContext() as ctx:
        var slots = List[Slot]()
        slots.append(Slot(ctx))
        slots.append(Slot(ctx))
        ctx.synchronize()
        print(
            "task,mode,workers,batch,trial,rows,h2d_bytes,batches,wall_ns,h2d_ns,kernel_ns,d2h_ns"
        )
        if path.endswith(".sam"):
            experiment[SAM_GC](ctx, path, 1, limit, batch, trials, slots)
        else:
            comptime for task in range(3):
                experiment[task](ctx, path, w, limit, batch, trials, slots)
