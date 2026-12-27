"""Reuse one packed batch and download exactly one score per read."""

from std.time import perf_counter_ns
from blazeseq import FastqReader, Seq, Encoding
from blazeseq.io import Reader
from max.gpu.host import DeviceContext
from examples.nw_gpu.kernels import MAX_REF_LEN, needleman_wunsch_cpu, nw_kernel

comptime RECORDS = 65536
comptime PINNED = 128 * 1024 * 1024


@fieldwise_init
struct Scores(Movable):
    var reads: Int
    var bases: Int
    var checksum: Int
    var compute_ns: Int


def run_gpu[
    verify: Bool, profile: Bool, R: Reader
](
    ctx: DeviceContext,
    mut reader: FastqReader[R],
    reference: String,
    mut check: Optional[FastqReader[R]],
    expected: Span[Int32, _],
    batch_size: Int = RECORDS,
) raises -> Scores:
    """Check against raw views in the example or precomputed scores in the benchmark.
    """
    var n = reference.byte_length()
    if n < 1 or n > MAX_REF_LEN:
        raise Error("Expected a reference of 1 to 256 bases")
    var batches = reader.device_batches[Seq[Encoding.dna2n]](
        ctx, max_records=batch_size, pinned_bytes=PINNED
    )
    var ref_host = ctx.enqueue_create_host_buffer[.uint8](n)
    var ref_device = ctx.enqueue_create_buffer[.uint8](n)
    var scores = ctx.enqueue_create_buffer[.int32](batch_size)
    var host = ctx.enqueue_create_host_buffer[.int32](batch_size)
    ctx.synchronize()
    for i in range(n):
        ref_host[i] = reference.as_bytes()[i]
    ctx.enqueue_copy(ref_device, ref_host)
    var result = Scores(0, 0, 0, 0)
    var first = batches.next_batch()
    if first:
        var batch = first.take()
        while True:
            var count = batch.num_records
            var start = 0
            comptime if profile:
                ctx.synchronize()
                start = Int(perf_counter_ns())
            ctx.enqueue_function[nw_kernel](
                ref_device,
                Int32(n),
                batch.sequence_buffer,
                Int64(len(batch.sequence_buffer)),
                batch.ends,
                Int32(count),
                scores,
                grid_dim=(count + 127) // 128,
                block_dim=128,
            )
            comptime if profile:
                ctx.synchronize()
                result.compute_ns += Int(perf_counter_ns()) - start
            ctx.enqueue_copy(
                host.create_sub_buffer[.int32](0, count),
                scores.create_sub_buffer[.int32](0, count),
            )
            ctx.synchronize()
            for i in range(count):
                result.checksum += Int(host[i])
                comptime if verify:
                    var index = result.reads + i
                    var score: Int32
                    if check:
                        var record = check.value().next_view()
                        if not record:
                            raise Error("CPU input ended early")
                        score = needleman_wunsch_cpu(
                            reference, record.value().sequence().as_bytes()
                        )
                    else:
                        if index >= len(expected):
                            raise Error("Missing CPU score")
                        score = expected[index]
                    if host[i] != score:
                        raise Error(
                            "Score mismatch at read ",
                            index + 1,
                            ": GPU ",
                            host[i],
                            " CPU ",
                            score,
                        )
            result.reads += count
            result.bases += Int(batch.seq_len)
            if not batches.read_into(batch):
                break
    comptime if verify:
        if check:
            if check.value().next_view():
                raise Error("GPU input ended early")
        elif result.reads != len(expected):
            raise Error("GPU score count mismatch")
    return result^


def check_alignments[
    R: Reader
](
    ctx: DeviceContext,
    mut reader: FastqReader[R],
    var check: FastqReader[R],
    reference: String,
    *,
    batch_size: Int = RECORDS,
) raises -> Int:
    var other = Optional(check^)
    var empty = List[Int32]()
    return run_gpu[True, False](
        ctx, reader, reference, other, Span(empty), batch_size
    ).reads
