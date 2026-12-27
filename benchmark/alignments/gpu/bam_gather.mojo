"""Native record gather with identical row IDs and checked host outputs."""
from std.sys import argv
from std.time import perf_counter_ns
from max.gpu.host import DeviceContext, DeviceBuffer
from blazeseq import (
    BamReader,
    DeviceBamBatch,
    DeviceBamGather,
    StagedBamBatch,
    AlignmentBatch,
)


struct Chunk(Movable):
    var src: DeviceBamBatch
    var host: StagedBamBatch
    var ids: DeviceBuffer[.int64]
    var order: List[Int64]
    var dst: DeviceBamBatch
    var outbuf: StagedBamBatch

    def __init__(
        out self, ctx: DeviceContext, var src: DeviceBamBatch, task: Int
    ) raises:
        var host = src.copy_to_host(ctx)
        var v = host.view()
        var n = len(v)
        var order = List[Int64]()
        var size = 0
        for i in range(0, n, 4 if task == 1 else 1):
            var j = n - 1 - i if task == 2 else i
            order.append(Int64(j))
            size += len(v.encoded_record(j))
        var ids = ctx.enqueue_create_buffer[.int64](len(order))
        var staging = ctx.enqueue_create_host_buffer[.int64](len(order))
        ctx.synchronize()
        staging.as_span().copy_from(Span(order))
        ctx.enqueue_copy(ids, staging)
        self.dst = DeviceBamBatch(
            ctx.enqueue_create_buffer[.uint8](size),
            ctx.enqueue_create_buffer[.int64](len(order) + 1),
        )
        self.outbuf = StagedBamBatch(
            ctx.enqueue_create_host_buffer[.uint8](size),
            ctx.enqueue_create_host_buffer[.int64](len(order) + 1),
        )
        ctx.synchronize()
        self.src = src^
        self.host = host^
        self.ids = ids^
        self.order = order^

    def check(self) raises:
        var v = self.host.view()
        var result = self.outbuf.view()
        for i in range(len(self.order)):
            if result.encoded_record(i) != v.encoded_record(Int(self.order[i])):
                raise Error("Wrong gathered record ", i)

    def download(self, ctx: DeviceContext) raises:
        ctx.enqueue_copy(self.outbuf.data, self.dst.data)
        ctx.enqueue_copy(self.outbuf.offsets, self.dst.offsets)

    def resident_cpu(mut self, task: Int) raises:
        var data = self.outbuf.data.as_span()
        var offsets = self.outbuf.offsets.as_span()
        if task == 0:
            data.copy_from(self.host.data.as_span())
            offsets.copy_from(self.host.offsets.as_span())
            return
        var v = self.host.view()
        var pos = 0
        offsets[0] = 0
        for i in range(len(self.order)):
            var raw = v.encoded_record(Int(self.order[i]))
            data[pos : pos + len(raw)].copy_from(raw)
            pos += len(raw)
            offsets[i + 1] = Int64(pos)


def file_cpu(
    path: String, workers: Int, mut chunks: List[Chunk], task: Int
) raises:
    var stream = BamReader(path, workers=workers).batches()
    var pending = stream.next_batch()
    for t in range(len(chunks)):
        ref c = chunks[t]
        var data = c.outbuf.data.as_span()
        var offsets = c.outbuf.offsets.as_span()
        var pos = 0
        var row = 0
        var emitted = 0
        offsets[0] = 0
        while row < c.src.num_records:
            if not pending:
                raise Error("Missing CPU records")
            ref batch = pending.value()
            var n = min(len(batch), c.src.num_records - row)
            var part = AlignmentBatch(
                batch._window.copy(), batch._start, batch._start + n
            )
            if task == 0:
                var size = part.encoded_size()
                part._copy_into(
                    data[pos : pos + size],
                    offsets[row : row + n + 1],
                    pos,
                    size,
                )
                pos += size
                emitted += n
            else:
                # Read native rows directly from the CPU reader's window.
                ref storage = part._window[].storage
                for i in range(
                    ((-row) & 3) if task == 1 else 0, n, 4 if task == 1 else 1
                ):
                    ref r = storage.rows[part._start + i]
                    var raw = (
                        Span(storage.split) if r.start
                        < 0 else Span(storage.data)[
                            Int(r.start) - 4 : Int(r.end)
                        ]
                    )
                    if task == 2:
                        var end = len(data) - pos
                        data[end - len(raw) : end].copy_from(raw)
                        offsets[len(c.order) - emitted] = Int64(end)
                    else:
                        data[pos : pos + len(raw)].copy_from(raw)
                        offsets[emitted + 1] = Int64(pos + len(raw))
                    pos += len(raw)
                    emitted += 1
            row += n
            batch._start += n
            if not len(batch):
                pending = stream.next_batch()
        if pos != len(data) or emitted != len(c.order):
            raise Error("Wrong CPU output extent")
    if pending:
        raise Error("Extra CPU rows")


def run(ctx: DeviceContext, path: String, task: Int, trials: Int) raises:
    var chunks = List[Chunk]()
    var rows = 0
    var size = 0
    var input_rows = 0
    var source = BamReader(path, workers=8).device_batches(ctx)
    while case .some(var batch) = source.next_batch():
        input_rows += batch.num_records
        var chunk = Chunk(ctx, batch^, task)
        rows += len(chunk.order)
        size += len(chunk.outbuf.data)
        chunks.append(chunk^)
    if not input_rows or trials < 1:
        raise Error("Expected nonempty input and positive trial count")
    var gather = DeviceBamGather(ctx)
    ctx.synchronize()
    for workers in [0, 1, 4, 8, 16]:
        for trial in range(trials + 1):
            for k in range(2):
                var gpu = (trial + k) % 2
                var start = perf_counter_ns()
                if not gpu:
                    if workers:
                        file_cpu(path, workers, chunks, task)
                    else:
                        for t in range(len(chunks)):
                            ref c = chunks[t]
                            c.resident_cpu(task)
                elif workers:
                    var stream = BamReader(
                        path, workers=workers
                    ).device_batches(ctx)
                    var pending = stream.next_batch()
                    for i in range(len(chunks)):
                        ref c = chunks[i]
                        ref src = pending.value()
                        if i and not stream.read_into(src):
                            raise Error("Missing GPU chunk")
                        if src.num_records != c.src.num_records:
                            raise Error("GPU boundaries changed")
                        if gather.gather_into(
                            ctx, src, c.ids, len(c.order), c.dst
                        ) != len(c.outbuf.data):
                            raise Error("Wrong file gather size")
                        c.download(ctx)
                    if stream.read_into(pending.value()):
                        raise Error("Extra GPU chunk")
                    ctx.synchronize()
                else:
                    for i in range(len(chunks)):
                        ref c = chunks[i]
                        if gather.gather_into(
                            ctx, c.src, c.ids, len(c.order), c.dst
                        ) != len(c.outbuf.data):
                            raise Error("Wrong resident gather size")
                var elapsed = perf_counter_ns() - start
                if gpu and not workers:
                    for t in range(len(chunks)):
                        ref c = chunks[t]
                        c.download(ctx)
                    ctx.synchronize()
                for t in range(len(chunks)):
                    ref c = chunks[t]
                    c.check()
                if trial:
                    print(
                        task,
                        gpu,
                        workers,
                        trial,
                        input_rows,
                        rows,
                        size,
                        len(chunks),
                        elapsed,
                        sep=",",
                    )


def main() raises:
    var args = argv()
    with DeviceContext() as ctx:
        print("task,gpu,workers,trial,input,rows,bytes,chunks,ns")
        for task in range(3):
            run(ctx, String(args[1]), task, Int(String(args[2])))
