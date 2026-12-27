"""Check interval clipping, CIGAR movement and accumulating across batches."""
from std.testing import assert_equal, assert_true
from max.gpu.host import DeviceContext
from blazeseq import BamReader, BamWriter, MemoryReader, SamReader
from examples.bam_gpu_pileup.aggregate import (
    Region,
    capacity,
    cpu_row,
    finish,
    launch,
)


def fixture() raises -> List[Byte]:
    var text = String(
        "@HD\tVN:1.6\n@SQ\tSN:r\tLN:100\n@SQ\tSN:s\tLN:100\n"
        "a\t0\tr\t2\t30\t1H1S2M1I1=1D1N1X1P2M\t*\t0\t0\tACGTANCT\t55555455\n"
        "b\t16\tr\t3\t29\t2M\t*\t0\t0\tTA\t*\n"
        "c\t1024\tr\t3\t60\t1M\t*\t0\t0\tA\tI\n"
        "d\t256\tr\t3\t60\t1M\t*\t0\t0\tA\tI\n"
        "e\t0\ts\t3\t60\t1M\t*\t0\t0\tA\tI\n"
    )
    var src = SamReader(MemoryReader(text^))
    var data = List[Byte]()
    with BamWriter(data, src.header()) as writer:
        while case .some(row) = src.next_view():
            writer.write(row)
    return data^


def check[
    full: Bool, lanes: Int
](ctx: DeviceContext, r: Region, expected: List[Int64]) raises:
    var data = fixture()
    var reader = BamReader(MemoryReader(data.copy()))
    var host = List[Int64](length=capacity[full](r.size), fill=0)
    while case .some(row) = reader.next_view():
        cpu_row[full, False](
            row, r, host.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
        )
    finish[full](host, r)
    var stream = BamReader(MemoryReader(data^)).device_batches(
        ctx, max_records=1
    )
    var dst = ctx.enqueue_create_buffer[.int64](len(host))
    dst.enqueue_fill(0)
    while case .some(var batch) = stream.next_batch():
        launch[full, lanes](ctx, batch, r, dst)
    var actual = List[Int64](length=len(host), fill=0)
    ctx.enqueue_copy(actual, dst)
    ctx.synchronize()
    finish[full](actual, r)
    assert_true(actual == host)
    assert_equal(len(actual) - (1 if full else 2), len(expected))
    for i in range(len(expected)):
        assert_equal(actual[i], expected[i])


def main() raises:
    with DeviceContext() as ctx:
        var r = Region(0, 2, 6, 0, 0)
        check[False, 1](ctx, r, [2, 2, 0, 0, 1, 1])
        # Six positions in each column, spanning both ends of the interval.
        var expected: List[Int64] = [0, 2, 0, 0, 0, 0]  # A
        expected.extend([0, 0, 0, 0, 0, 1])  # C
        expected.extend([1, 0, 0, 0, 0, 0])  # G
        expected.extend([1, 0, 0, 0, 0, 0])  # T
        expected.extend([0, 0, 0, 0, 1, 0])  # N
        expected.extend([0, 0, 1, 0, 0, 0])  # Deletion
        expected.extend([1, 1, 0, 0, 0, 0])  # Reverse
        expected.extend([20, 20, 0, 0, 19, 20])  # Phred sum
        check[True, 1](ctx, r, expected)
        check[True, 32](ctx, r, expected)
        r.mapq = 30
        check[False, 1](ctx, r, [1, 1, 0, 0, 1, 1])
        r.mapq = 0
        r.baseq = 20
        expected[1] = 1
        for i in [18, 28, 36, 37, 46]:
            expected[i] = 0
        check[True, 32](ctx, r, expected)
