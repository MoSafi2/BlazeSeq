"""Exercise the same borrowed GPU rows on streamed and standalone uploads."""

from std.testing import TestSuite, assert_equal, assert_raises

from max.gpu import global_idx
from max.gpu.host import DeviceContext

from blazeseq import (
    Both,
    DeviceFastqBatch,
    Encoding,
    Fastq,
    FastqReader,
    MemoryReader,
    PackedDnaView,
    Qual,
    Seq,
)


# The representation depends on the compile-time encoding in these tests.
def base[
    e: Int, o: ImmOrigin
](
    seq: (Span[Byte, o] if e == Encoding.raw else PackedDnaView[e, o]), i: Int
) -> Byte:
    comptime if e == Encoding.raw:
        return rebind[Span[Byte, o]](seq)[i]
    else:
        return rebind[PackedDnaView[e, o]](seq)[i]


def inspect_row[
    e: Int
](reads: Fastq[e].View, dst: MutPointer[Int64, MutUntrackedOrigin]):
    var i = global_idx.x
    if i >= len(reads):
        return
    var row = reads[i]
    dst[unsafe_offset=i] = Int64(
        reads.start(i) * 100000
        + reads.length(i) * 1000
        + Int(row.id()[0])
        + Int(base[e, ImmUntrackedOrigin](row.sequence(), 0))
        + Int(row.quality()[0])
        + Int(reads.quality_offset)
        + Int(reads.is_solexa)
    )


def check_rows[e: Int](ctx: DeviceContext, batch: Fastq[e]) raises:
    var outbuf = ctx.enqueue_create_buffer[.int64](len(batch))
    var host = ctx.enqueue_create_host_buffer[.int64](len(batch))
    ctx.enqueue_function[inspect_row[e]](
        batch.view(), outbuf, grid_dim=1, block_dim=32
    )
    ctx.enqueue_copy(host, outbuf)
    ctx.synchronize()
    assert_equal(Int(host[0]), 31000 + 97 + 65 + 73 + 64 + 1)
    assert_equal(Int(host[1]), 3100000 + 2000 + 98 + 67 + 74 + 64 + 1)


def check_layout[e: Int](ctx: DeviceContext) raises:
    var text = (
        String("@a\n")
        + String("A") * 31
        + "\n+\n"
        + String("I") * 31
        + "\n@b\nCG\n+\nJK\n"
    )
    var reader = FastqReader(MemoryReader(text.copy()), "solexa")
    var pending = reader.next_batch()
    var cpu = pending.take()
    var device = cpu.to_device[Fastq[e]](ctx)
    check_rows(ctx, device)
    assert_equal(String(device.copy_to_host(ctx)), text)
    var seqs = device.copy_columns_to_host[Seq[e]](ctx)
    assert_equal(len(seqs), 2)
    assert_equal(
        base[e, type_of(seqs.data.as_span()).origin](seqs[1], 1), Byte(71)
    )
    with assert_raises():
        _ = seqs[-1]
    var qualities = device.copy_columns_to_host[Qual](ctx)
    assert_equal(qualities.is_solexa, True)
    assert_equal(qualities.quality_offset, Byte(64))
    assert_equal(qualities[1][0], Byte(74))
    var paired = device.copy_columns_to_host[Both[e]](ctx)
    assert_equal(
        base[e, type_of(paired.sequences.data.as_span()).origin](
            paired[1].sequence(), 0
        ),
        Byte(67),
    )
    assert_equal(paired[1].quality()[1], Byte(75))
    var seq = cpu.to_device[Seq[e]](ctx)
    var seq_host = seq.copy_columns_to_host(ctx)
    assert_equal(
        base[e, type_of(seq_host.data.as_span()).origin](seq_host[1], 0),
        Byte(67),
    )
    var both = cpu.to_device[Both[e]](ctx)
    var both_host = both.copy_columns_to_host(ctx)
    assert_equal(both_host[1].quality()[1], Byte(75))
    var streamed = FastqReader(MemoryReader(text^), "solexa")
    var batches = streamed.device_batches[Fastq[e]](ctx)
    while case .some(batch) = batches.next_batch():
        check_rows(ctx, batch)


def test_upload_layouts() raises:
    with DeviceContext() as ctx:
        check_layout[Encoding.raw](ctx)
        check_layout[Encoding.dna2](ctx)
        check_layout[Encoding.dna2n](ctx)
        var r = FastqReader(MemoryReader("@x\nN\n+\nI\n"))
        var batch = r.next_batch()
        var raw: DeviceFastqBatch = batch.value().to_device(ctx)
        assert_equal(len(raw), 1)
        var qual = batch.value().to_device[Qual](ctx)
        var host = qual.copy_columns_to_host(ctx)
        assert_equal(host[0][0], Byte(73))
        with assert_raises(contains="Unsupported base"):
            _ = batch.value().to_device[Seq[Encoding.dna2]](ctx)


def test_live_ranges_and_retention() raises:
    with DeviceContext() as ctx:
        var r = FastqReader(
            MemoryReader(
                String("@a\n")
                + String("A") * 66
                + "\n+\n"
                + String("I") * 66
                + "\n@b\nC\n+\nJ\n@c\nN\n+\nK\n"
            )
        )
        var batches = r.device_batches[Both[Encoding.dna2n]](ctx, max_records=2)
        var first = batches.next_batch()
        var dst = first.take()
        var old = dst.copy_columns_to_host(ctx)
        assert_equal(batches.read_into(dst), True)
        var seq = dst.copy_columns_to_host[Seq[Encoding.dna2n]](ctx)
        var qual = dst.copy_columns_to_host[Qual](ctx)
        assert_equal(len(seq), 1)
        assert_equal(len(seq.data), 3)
        assert_equal(seq[0].is_unknown(0), True)
        assert_equal(qual[0][0], Byte(75))
        assert_equal(old[1].quality()[0], Byte(74))
        assert_equal(old[1].sequence()[0], Byte(67))


def compare_columns(
    seqs: Seq[Encoding.raw].View,
    quals: Qual.View,
    both: Both[Encoding.dna2n].View,
    result: MutPointer[Int64, MutUntrackedOrigin],
):
    for i in range(len(seqs)):
        var row = both[i]
        var matches = len(row) == len(seqs[i]) and len(row) == len(quals[i])
        for j in range(len(row)):
            matches = matches and row.sequence()[j] == seqs[i][j]
            matches = matches and row.quality()[j] == quals[i][j]
        result[unsafe_offset=i] = Int64(matches)


def test_partial_launch_arguments() raises:
    with DeviceContext() as ctx:
        var reader = FastqReader(
            MemoryReader("@a\nACGT\n+\nIJKL\n@b\nNG\n+\nAB\n")
        )
        var pending = reader.next_batch()
        var batch = pending.take()
        var seqs = batch.to_device[Seq[Encoding.raw]](ctx)
        var quals = batch.to_device[Qual](ctx)
        var both = batch.to_device[Both[Encoding.dna2n]](ctx)
        var result = ctx.enqueue_create_buffer[.int64](len(batch))
        var host = ctx.enqueue_create_host_buffer[.int64](len(batch))
        ctx.enqueue_function[compare_columns](
            seqs.view(),
            quals.view(),
            both.view(),
            result,
            grid_dim=1,
            block_dim=1,
        )
        ctx.enqueue_copy(host, result)
        ctx.synchronize()
        for i in range(len(batch)):
            assert_equal(host[i], Int64(1))


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
