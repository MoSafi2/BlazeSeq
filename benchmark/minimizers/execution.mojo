"""Bounded FASTQ to host-visible sketches, with optional verification."""

from max.gpu.host import DeviceBuffer, DeviceContext, HostBuffer
from std.time import perf_counter_ns
from blazeseq import FastqReader, Seq, Encoding
from blazeseq.io import Readable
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


def timestamp[profile: Bool](ctx: DeviceContext) raises -> Int:
    """Only synchronized profiling trials wait at stage boundaries."""
    comptime if profile:
        ctx.synchronize()
        return Int(perf_counter_ns())
    else:
        return 0


def exclusive_scan(
    ctx: DeviceContext,
    offsets: DeviceBuffer[.uint32],
    totals: DeviceBuffer[.uint32],
    tasks: Int,
) raises:
    """Replace task counts with output offsets and append the total."""
    var groups = (tasks + GROUP - 1) // GROUP
    ctx.enqueue_function[local_scan](
        offsets,
        totals,
        Int32(tasks),
        grid_dim=(groups + 127) // 128,
        block_dim=128,
    )
    ctx.enqueue_function[scan](totals, Int32(groups), grid_dim=1, block_dim=1)
    ctx.enqueue_function[add_prefix](
        offsets,
        totals,
        Int32(tasks),
        grid_dim=(tasks + 127) // 128,
        block_dim=128,
    )


def check_sketches[
    R: Readable
](
    mut reader: FastqReader[R],
    offsets: HostBuffer[.uint32],
    hashes: HostBuffer[.uint64],
    positions: HostBuffer[.uint32],
    first_read: Int,
    n: Int,
    parts: Int,
) raises:
    """Compare every compacted entry with the CPU sketch in read order."""
    var expected = Sketch()
    for i in range(n):
        var record = reader.next_view()
        if not record:
            raise Error("Missing CPU input")
        expected.clear()
        expected.extract(record.value().sequence().as_bytes())
        var lo = Int(offsets[i * parts])
        var hi = Int(offsets[(i + 1) * parts])
        if hi - lo != len(expected.hashes):
            raise Error("Sketch length mismatch at read ", first_read + i)
        for j in range(hi - lo):
            if (
                expected.hashes[j] != hashes[lo + j]
                or expected.positions[j] != positions[lo + j]
            ):
                raise Error(
                    "Sketch mismatch at read ",
                    first_read + i,
                    " entry ",
                    j,
                )


def run_gpu[
    stage: Bool, verify: Bool, profile: Bool, R: Readable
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
    var staged = Int(perf_counter_ns())
    var first = batches.next_batch()
    if not first:
        comptime if verify:
            if check.value().next_view():
                raise Error("Missing GPU input")
        return stats^
    var batch = first.take()
    var offsets = ctx.enqueue_create_buffer[.uint32](limit + 1)
    var host_offsets = ctx.enqueue_create_host_buffer[.uint32](limit + 1)
    var totals = ctx.enqueue_create_buffer[.uint32](
        (limit + GROUP - 1) // GROUP + 1
    )
    while True:
        comptime if profile:
            ctx.synchronize()
            stats.staging += Int(perf_counter_ns()) - staged

        var n = len(batch)
        var size = max(1, Int(batch.seq_len))
        # Keep the number of scan elements bounded by the record budget.
        var parts = min(128, limit // n) if size > 1000 * n else 1
        var tasks = n * parts
        var blocks = (tasks + 127) // 128
        # Each read owns at most one entry per base. Only copy live entries.
        var hashes = ctx.enqueue_create_buffer[.uint64](size)
        var positions = ctx.enqueue_create_buffer[.uint32](size)
        var scratch_size = size if stage else 1
        var staged_hashes = ctx.enqueue_create_buffer[.uint64](scratch_size)
        var staged_positions = ctx.enqueue_create_buffer[.uint32](scratch_size)

        # Account for allocated capacity, including reusable input buffers.
        stats.scratch = max(stats.scratch, 12 * scratch_size if stage else 0)
        stats.peak = max(
            stats.peak,
            12 * (size + scratch_size)
            + 4 * (limit + 1)
            + 4 * len(totals)
            + 4 * len(batch.sequence_buffer)
            + 8 * len(batch.ends),
        )
        var reads = batch.view()

        var start = timestamp[profile](ctx)
        # Count entries per task, optionally retaining each candidate.
        ctx.enqueue_function[extract[STAGE if stage else COUNT]](
            reads,
            Int32(parts),
            offsets,
            staged_hashes,
            staged_positions,
            grid_dim=blocks,
            block_dim=128,
        )
        var counted = timestamp[profile](ctx)

        exclusive_scan(ctx, offsets, totals, tasks)
        var scanned = timestamp[profile](ctx)

        # Fill the compact output by gathering or recomputing candidates.
        comptime if stage:
            ctx.enqueue_function[gather](
                reads,
                Int32(parts),
                offsets,
                staged_hashes,
                staged_positions,
                hashes,
                positions,
                grid_dim=blocks,
                block_dim=128,
            )
        else:
            ctx.enqueue_function[extract[WRITE]](
                reads,
                Int32(parts),
                offsets,
                hashes,
                positions,
                grid_dim=blocks,
                block_dim=128,
            )
        var compacted = timestamp[profile](ctx)

        # Read the live offsets first to size both downloads.
        ctx.enqueue_copy(
            host_offsets.create_sub_buffer[.uint32](0, tasks + 1),
            offsets.create_sub_buffer[.uint32](0, tasks + 1),
        )
        ctx.synchronize()
        var total = Int(host_offsets[tasks])
        var host_hashes = ctx.enqueue_create_host_buffer[.uint64](max(total, 1))
        var host_positions = ctx.enqueue_create_host_buffer[.uint32](
            max(total, 1)
        )
        if total:
            ctx.enqueue_copy(
                host_hashes, hashes.create_sub_buffer[.uint64](0, total)
            )
            ctx.enqueue_copy(
                host_positions, positions.create_sub_buffer[.uint32](0, total)
            )
        ctx.synchronize()
        comptime if profile:
            stats.first += counted - start
            stats.prefix += scanned - counted
            stats.finish += compacted - scanned
            stats.download += Int(perf_counter_ns()) - compacted
        comptime if verify:
            check_sketches(
                check.value(),
                host_offsets,
                host_hashes,
                host_positions,
                stats.reads,
                n,
                parts,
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
