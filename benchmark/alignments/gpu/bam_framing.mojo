"""Compare the public adapter with direct pinned inflation and Mojo GPU framing."""
from std.pathlib import Path
from std.sys import argv
from std.sys.info import num_logical_cores
from std.time import perf_counter_ns
from max.gpu.host import DeviceContext, HostBuffer
from blazeseq import BamReader, DeviceBamBatch
from blazeseq.io import BufferedReader, FileReader
from blazeseq.io.bgzf import _frame
from blazeseq.io._pool import _Pool, _submit, _wait
from hybrid import Job, Target
from blazeseq.bam._framing import Scratch, TILE
from exact_kernels import serial, checkpoints


@fieldwise_init
struct Stats(ImplicitlyCopyable):
    var rows: Int
    var size: Int
    var batches: Int
    var carries: Int
    var retries: Int


def inflate[
    hinted: Bool
](
    mut src: BufferedReader[FileReader],
    mut jobs: List[Job],
    mut pool: _Pool,
    dst: Target,
    capacity: Int,
    mut members: List[Int64],
) raises -> Int:
    # Same four-member jobs as the hybrid benchmark. A member which would
    # overflow the window stays buffered for the next call.
    var used = 0
    var submitted = 0
    var done = False
    while not done:
        var j = submitted % len(jobs)
        if submitted >= len(jobs):
            _wait(pool._ptr(), j)
            if jobs[j].failed:
                raise Error("BGZF decode failed")
        ref job = jobs[j]
        job.frames.clear()
        job.data.clear()
        job.dst = dst.unsafe_offset(used)
        while len(job.frames) < 4 and len(job.data) < 65536:
            var size, n = _frame(src)
            if not size or used + n > capacity:
                done = True
                break
            comptime if hinted:
                # Coalesce abnormally tiny members so metadata stays bounded.
                if n and (
                    not len(members)
                    or used - Int(members[len(members) - 1]) >= TILE
                ):
                    members.append(Int64(used))
            job.frames.append((size, n))
            job.data.extend(src.take(size))
            used += n
        if len(job.frames):
            _submit(pool._ptr(), j, job, False)
            submitted += 1
    for j in range(min(submitted, len(jobs))):
        _wait(pool._ptr(), j)
        if jobs[j].failed:
            raise Error("BGZF decode failed")
    return used


def hints[
    dense: Bool, o: MutOrigin
](
    members: List[Int64],
    drop: Int,
    carry: Int,
    n: Int,
    positions: Span[Int64, o],
) -> Int:
    # Position zero is always a known boundary. The prefix may be the tail
    # of a previous window, so the first new member need not start at zero.
    positions[0] = 0
    var count = 1
    for i in range(len(members) + 1):
        var next_pos = n
        if i < len(members):
            next_pos = Int(members[i]) - drop + carry
            if next_pos <= 0:
                continue
        comptime if dense:
            var pos = Int(positions[count - 1]) + TILE
            while pos < next_pos:
                positions[count] = Int64(pos)
                count += 1
                pos += TILE
        if next_pos < n:
            positions[count] = Int64(next_pos)
            count += 1
    return count


def framed[
    verify: Bool, strategy: Int = 0, profile: Bool = False, local: Bool = False
](ctx: DeviceContext, path: String, workers: Int, cap: Int) raises -> Stats:
    # Reuse the production header validator. This benchmark reopens the file
    # and skips the validated header in the direct producer, including both
    # opens and the redundant prefix decode in its timer.
    var reader = BamReader(path, capacity=4096)
    var skip = Int(reader._buffer.stream_position())
    var refs = reader.header().reference_count()
    var src = BufferedReader(FileReader(Path(path)), 524288)
    var pinned = List[HostBuffer[.uint8]]()
    var batches = List[DeviceBamBatch]()
    for _ in range(2):
        pinned.append(ctx.enqueue_create_host_buffer[.uint8](cap))
        batches.append(
            DeviceBamBatch(
                ctx.enqueue_create_buffer[.uint8](2 * cap),
                ctx.enqueue_create_buffer[.int64](2 * cap // 36 + 1),
            )
        )
    comptime hinted = strategy == 1 or strategy == 2
    comptime stride = 32 if strategy == 4 else 1
    comptime assert strategy <= 2 or not profile
    var prefix = 0
    var extra = (cap + TILE - 1) // TILE + 1 if hinted else 0
    comptime if strategy >= 4:
        extra = 1 + (2 * cap // 36) // stride
    var scratch = Scratch(ctx, 2 * cap, extra)
    var members = List[Int64](capacity=extra if hinted else 0)
    var positions = Optional[HostBuffer[.int64]]()
    comptime if hinted or strategy >= 4:
        positions = ctx.enqueue_create_host_buffer[.int64](len(scratch.starts))
    ctx.synchronize()
    var jobs = List[Job](capacity=workers * 3)
    for _ in range(workers * 3):
        jobs.append(
            Job(
                pinned[0]
                .as_span()
                .unsafe_ptr()
                .unsafe_origin_cast[MutUntrackedOrigin]()
            )
        )
    var pool = _Pool(len(jobs), workers)
    var result = Stats(0, 0, 0, 0, 0)
    var i = 0
    var pending = 0
    try:
        while True:
            # Inflate the next window while the GPU processes the previous one.
            members.clear()
            var used = inflate[hinted](
                src,
                jobs,
                pool,
                pinned[i]
                .as_span()
                .unsafe_ptr()
                .unsafe_origin_cast[MutUntrackedOrigin](),
                cap,
                members,
            )
            var drop = min(skip, used)
            skip -= drop
            if used and drop == used:
                continue
            var carry = 0
            if pending:
                ctx.synchronize()
                ref prev = batches[1 - i]
                prev.num_records = Int(scratch.host[0])
                prev.num_bytes = Int(scratch.host[1])
                result.retries += Int(scratch.host[2])
                if prev.num_records < 0 or scratch.host[2] < 0:
                    raise Error("Invalid BAM layout")
                carry = pending - prev.num_bytes
                if carry > cap:
                    raise Error("Partial record exceeds carry capacity")
                if carry:
                    result.carries += 1
                if prev.num_records:
                    result.rows += prev.num_records
                    result.size += prev.num_bytes
                    result.batches += 1
                    comptime if verify:
                        var host = prev.copy_to_host(ctx)
                        var view = host.view()
                        for j in range(len(view)):
                            var row = reader.next_view()
                            if (
                                not row
                                or view.encoded_record(j)[4:]
                                != row.value()._data
                            ):
                                raise Error("Device record mismatch")
            if not used:
                if carry or skip:
                    raise Error("Truncated BAM stream")
                break
            ref batch = batches[i]
            if carry:
                ctx.enqueue_copy(
                    batch.data.create_sub_buffer[.uint8](0, carry),
                    batches[1 - i].data.create_sub_buffer[.uint8](
                        pending - carry, carry
                    ),
                )
            ctx.enqueue_copy(
                batch.data.create_sub_buffer[.uint8](carry, used - drop),
                pinned[i].create_sub_buffer[.uint8](drop, used - drop),
            )
            pending = carry + used - drop
            var probes = 0
            comptime if hinted:
                # Reuse the rank scratch until the subsequent scan overwrites it.
                ref host_pos = positions.value()
                probes = hints[strategy == 2](
                    members, drop, carry, pending, host_pos.as_span()
                )
                ctx.enqueue_copy(
                    scratch.ranks.create_sub_buffer[.int64](0, probes),
                    host_pos.create_sub_buffer[.int64](0, probes),
                )
            comptime if strategy == 3:
                ctx.enqueue_function[serial](
                    batch.data,
                    Int64(pending),
                    batch.offsets,
                    scratch.info,
                    grid_dim=1,
                    block_dim=1,
                )
                ctx.enqueue_copy(scratch.host, scratch.info)
            elif strategy >= 4:
                checkpoints[stride](
                    ctx,
                    scratch,
                    batch,
                    pinned[i].as_span()[drop:used],
                    carry,
                    prefix,
                    positions.value(),
                )
            else:
                scratch.enqueue[hinted, local](
                    ctx, batch, pending, refs, probes
                )
            comptime if profile:
                # Replay on resident bytes after a warmup. Restore the hints
                # each time because the prefix scan reuses that allocation.
                ctx.synchronize()
                var begin = perf_counter_ns()
                for _ in range(8):
                    comptime if hinted:
                        ctx.enqueue_copy(
                            scratch.ranks.create_sub_buffer[.int64](0, probes),
                            positions.value().create_sub_buffer[.int64](
                                0, probes
                            ),
                        )
                    scratch.enqueue[hinted, local](
                        ctx, batch, pending, refs, probes
                    )
                ctx.synchronize()
                var elapsed = (perf_counter_ns() - begin) // 8
                var count = probes if hinted else (pending + TILE - 1) // TILE
                var starts = List[Int64](length=count, fill=0)
                ctx.enqueue_copy(
                    starts, scratch.starts.create_sub_buffer[.int64](0, count)
                )
                ctx.synchronize()
                var active = 0
                for pos in starts:
                    active += Int(pos >= 0)
                print(
                    ["tile", "member", "dense"][strategy],
                    pending,
                    scratch.host[0],
                    count,
                    active,
                    scratch.host[2],
                    elapsed,
                    sep=",",
                )
            i = 1 - i
    except e:
        pool.close()
        ctx.synchronize()
        raise e^
    pool.close()
    comptime if verify:
        if reader.next_view():
            raise Error("Missing records")
    return result


def current(
    ctx: DeviceContext, path: String, workers: Int, cap: Int, defaults: Bool
) raises -> Stats:
    var stream = BamReader(path, workers=workers).device_batches(
        ctx,
        pinned_bytes=33554432 if defaults else 2 * cap,
        max_records=65536 if defaults else cap // 36,
    )
    var result = Stats(0, 0, 0, 0, 0)
    var pending = stream.next_batch()
    if pending:
        var dst = pending.take()
        while True:
            result.rows += dst.num_records
            result.size += dst.num_bytes
            result.batches += 1
            if not stream.read_into(dst):
                break
    ctx.synchronize()
    return result


def main() raises:
    var args = argv()
    if len(args) < 4 or len(args) > 5:
        raise Error("Expected input.bam trials window_KiB [workers]")
    var path = String(args[1])
    var trials = Int(String(args[2]))
    var kib = Int(String(args[3]))
    var only = Int(String(args[4])) if len(args) == 5 else 0
    if trials < 0 or kib < 64 or kib > 65536 or only < 0 or only > 64:
        raise Error("Expected nonnegative trials, 64..65536 KiB, 0..64 workers")
    var cap = kib * 1024
    with DeviceContext() as ctx:
        print(
            "workers,mode,window_kib,trial,records,bytes,batches,carries,retries,ns"
        )
        var limit = only if only else min(64, max(1, num_logical_cores()))
        var w = only if only else 1
        while True:
            var expected = framed[True](ctx, path, w, cap)
            if not trials:
                print(
                    w,
                    "check",
                    kib,
                    0,
                    expected.rows,
                    expected.size,
                    expected.batches,
                    expected.carries,
                    expected.retries,
                    0,
                    sep=",",
                )
            else:
                for trial in range(trials + 1):
                    for j in range(3):
                        var mode = (j + trial) % 3
                        var start = perf_counter_ns()
                        var actual: Stats
                        if mode == 2:
                            actual = framed[False](ctx, path, w, cap)
                        else:
                            actual = current(ctx, path, w, cap, mode == 0)
                        var ns = perf_counter_ns() - start
                        if (
                            actual.rows != expected.rows
                            or actual.size != expected.size
                        ):
                            raise Error("Batch totals differ")
                        if trial:
                            print(
                                w,
                                ["public", "budget", "gpu"][mode],
                                kib,
                                trial,
                                actual.rows,
                                actual.size,
                                actual.batches,
                                actual.carries,
                                actual.retries,
                                ns,
                                sep=",",
                            )
            if w == limit:
                break
            w = min(w * 2, limit)
