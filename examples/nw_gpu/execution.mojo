"""Stream packed sequences and check scores against raw FASTQ views."""

from blazeseq import FastqReader, Seq, Encoding
from blazeseq.io import Reader
from max.gpu.host import DeviceContext
from examples.nw_gpu.kernels import MAX_REF_LEN, needleman_wunsch_cpu, nw_kernel


def check_alignments[
    R: Reader
](
    ctx: DeviceContext,
    mut reader: FastqReader[R],
    mut check: FastqReader[R],
    reference: String,
    *,
    batch_size: Int = 65536,
) raises -> Int:
    """Compare two readers over identical input, retaining one batch of scores.
    """
    var n = reference.byte_length()
    if n < 1 or n > MAX_REF_LEN:
        raise Error("Expected a reference of 1 to 256 bases")
    var batches = reader.device_batches[Seq[Encoding.dna2n]](
        ctx, max_records=batch_size
    )
    var ref_host = ctx.enqueue_create_host_buffer[.uint8](n)
    var ref_device = ctx.enqueue_create_buffer[.uint8](n)
    var scores = ctx.enqueue_create_buffer[.int32](batch_size)
    var host = ctx.enqueue_create_host_buffer[.int32](batch_size)
    ctx.synchronize()
    for i in range(n):
        ref_host[i] = reference.as_bytes()[i]
    ctx.enqueue_copy(ref_device, ref_host)
    var total = 0
    while case .some(batch) = batches.next_batch():
        var count = batch.num_records
        # The context stream orders the upload, kernel and score download.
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
        ctx.enqueue_copy(host, scores)
        ctx.synchronize()
        for i in range(count):
            var record = check.next_view()
            if not record:
                raise Error("CPU input ended early")
            var expected = needleman_wunsch_cpu(
                reference, record.value().sequence().as_bytes()
            )
            if host[i] != expected:
                raise Error(
                    String(
                        t"Read {total + i + 1} scored {host[i]} on GPU and"
                        t" {expected} on CPU"
                    )
                )
        total += count
    if check.next_view():
        raise Error("GPU input ended early")
    return total
