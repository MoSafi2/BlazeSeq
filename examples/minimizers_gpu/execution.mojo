"""Bounded FASTQ to host-visible sketches, with optional verification."""

from max.gpu.host import DeviceContext
from std.time import perf_counter_ns
from blazeseq import FastqReader, Seq, Encoding
from blazeseq.io import Reader
from .cpu import Sketch
from .kernels import (
    COUNT,
    STAGE,
    WRITE,
    extract,
    scan,
    gather,
    local_scan,
    add_prefix,
    GROUP,
)

comptime RECORDS = 65536
comptime PINNED = 6 * 1024 * 1024


struct Stats(Copyable, Movable):
    var reads: Int
    var bases: Int
    var entries: Int
    var staging: Int
    var compute: Int
    var first: Int
    var prefix: Int
    var finish: Int
    var download: Int
    var peak: Int
    var scratch: Int

    def __init__(out self):
        self.reads = 0
        self.bases = 0
        self.entries = 0
        self.staging = 0
        self.compute = 0
        self.first = 0
        self.prefix = 0
        self.finish = 0
        self.download = 0
        self.peak = 0
        self.scratch = 0


def run_gpu[
    stage: Bool, verify: Bool, profile: Bool, R: Reader
](
    ctx: DeviceContext,
    mut reader: FastqReader[R],
    var check: Optional[FastqReader[R]],
    limit: Int = RECORDS,
) raises -> Stats:
    var batches = reader.device_batches[Seq[Encoding.dna2n]](
        ctx, max_records=limit, pinned_bytes=PINNED
    )
    var stats = Stats()
    var expected = Sketch()
    var staged = Int(perf_counter_ns())
    var first = batches.next_batch()
    if not first:
        comptime if verify:
            if check.value().next_view():
                raise Error("Missing GPU input")
        return stats^
    var batch = first.take()
    var offsets = ctx.enqueue_create_buffer[.uint32](limit + 1)
    var host = ctx.enqueue_create_host_buffer[.uint32](limit + 1)
    var totals = ctx.enqueue_create_buffer[.uint32](
        (limit + GROUP - 1) // GROUP + 1
    )
    while True:
        comptime if profile:
            ctx.synchronize()
            stats.staging += Int(perf_counter_ns()) - staged
        var n = batch.num_records
        var size = max(1, Int(batch.seq_len))
        # Keep the number of scan elements bounded by the record budget.
        var parts = min(128, limit // n) if size > 1000 * n else 1
        var tasks = n * parts
        var blocks = (tasks + 127) // 128
        var groups = (tasks + GROUP - 1) // GROUP
        # Each read owns at most one entry per base. Only copy live entries.
        var hashes = ctx.enqueue_create_buffer[.uint64](size)
        var positions = ctx.enqueue_create_buffer[.uint32](size)
        var tmp = size if stage else 1
        var th = ctx.enqueue_create_buffer[.uint64](tmp)
        var tp = ctx.enqueue_create_buffer[.uint32](tmp)
        var words = Int64(len(batch.sequence_buffer))
        stats.scratch = max(stats.scratch, 12 * tmp if stage else 0)
        stats.peak = max(
            stats.peak,
            12 * (size + tmp)
            + 4 * (limit + 1)
            + 4 * len(totals)
            + 4 * Int(words)
            + 8 * len(batch.ends),
        )
        var start = 0
        comptime if profile:
            ctx.synchronize()
            start = Int(perf_counter_ns())
        ctx.enqueue_function[extract[STAGE if stage else COUNT]](
            batch.sequence_buffer,
            words,
            batch.ends,
            Int32(tasks),
            Int32(parts),
            offsets,
            th,
            tp,
            grid_dim=blocks,
            block_dim=128,
        )
        comptime if profile:
            ctx.synchronize()
            stats.first += Int(perf_counter_ns()) - start
            start = Int(perf_counter_ns())
        ctx.enqueue_function[local_scan](
            offsets,
            totals,
            Int32(tasks),
            grid_dim=(groups + 127) // 128,
            block_dim=128,
        )
        ctx.enqueue_function[scan](
            totals, Int32(groups), grid_dim=1, block_dim=1
        )
        ctx.enqueue_function[add_prefix](
            offsets, totals, Int32(tasks), grid_dim=blocks, block_dim=128
        )
        comptime if profile:
            ctx.synchronize()
            stats.prefix += Int(perf_counter_ns()) - start
            start = Int(perf_counter_ns())
        comptime if stage:
            ctx.enqueue_function[gather](
                batch.ends,
                Int32(tasks),
                Int32(parts),
                offsets,
                th,
                tp,
                hashes,
                positions,
                grid_dim=blocks,
                block_dim=128,
            )
        else:
            ctx.enqueue_function[extract[WRITE]](
                batch.sequence_buffer,
                words,
                batch.ends,
                Int32(tasks),
                Int32(parts),
                offsets,
                hashes,
                positions,
                grid_dim=blocks,
                block_dim=128,
            )
        comptime if profile:
            ctx.synchronize()
            stats.finish += Int(perf_counter_ns()) - start
            start = Int(perf_counter_ns())
        ctx.enqueue_copy(
            host.create_sub_buffer[.uint32](0, tasks + 1),
            offsets.create_sub_buffer[.uint32](0, tasks + 1),
        )
        ctx.synchronize()
        var total = Int(host[tasks])
        var hh = ctx.enqueue_create_host_buffer[.uint64](max(total, 1))
        var hp = ctx.enqueue_create_host_buffer[.uint32](max(total, 1))
        if total:
            ctx.enqueue_copy(hh, hashes.create_sub_buffer[.uint64](0, total))
            ctx.enqueue_copy(hp, positions.create_sub_buffer[.uint32](0, total))
        ctx.synchronize()
        comptime if profile:
            stats.download += Int(perf_counter_ns()) - start
        comptime if verify:
            for i in range(n):
                var record = check.value().next_view()
                if not record:
                    raise Error("Missing CPU input")
                expected.clear()
                expected.extract(record.value().sequence().as_bytes())
                var lo = Int(host[i * parts])
                var hi = Int(host[(i + 1) * parts])
                if hi - lo != len(expected.hashes):
                    raise Error(
                        "Sketch length mismatch at read ", stats.reads + i
                    )
                for j in range(hi - lo):
                    if (
                        expected.hashes[j] != hh[lo + j]
                        or expected.positions[j] != hp[lo + j]
                    ):
                        raise Error(
                            "Sketch mismatch at read ",
                            stats.reads + i,
                            " entry ",
                            j,
                        )
        stats.reads += n
        stats.bases += Int(batch.seq_len)
        stats.entries += total
        comptime if profile:
            staged = Int(perf_counter_ns())
        if not batches.read_into(batch):
            break
    comptime if verify:
        if check.value().next_view():
            raise Error("Missing GPU input")
    stats.compute = stats.first + stats.prefix + stats.finish
    return stats^
