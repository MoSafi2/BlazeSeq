"""Hardware tests for streaming FASTQ transfers. Kernels belong to the caller."""

from blazeseq import (
    FastqReader,
    MemoryReader,
    Fastq,
    Seq,
    Qual,
    Both,
    Encoding,
    PackedDnaView,
)
from max.gpu.host import DeviceContext
from blazeseq.io import Reader, ByteSink
from max.gpu import global_idx
from std.testing import assert_equal, assert_raises, TestSuite


def _decode[
    e: Int, i: ImmOrigin, o: MutOrigin
](
    words: ImmPointer[UInt32, i],
    dst: MutPointer[Byte, o],
    count: Int32,
    n: Int32,
):
    var tid = global_idx.x
    if tid < Int(n):
        var span = Span(unsafe_ptr=words, length=Int(count))
        var view = PackedDnaView[e, _](span, Int(n))
        dst[unsafe_offset=tid] = view[tid]


def _roundtrip[e: Int](ctx: DeviceContext) raises:
    var s = String("ACGT") * 8 + ("N" if e == 2 else "A")
    var row = String("@first\n") + s + "\n+\n" + String("I") * 33 + "\n"
    var short = String("@b\nTG\n+\nJK\n")
    var input = row + short
    var reader = FastqReader(
        MemoryReader(input * 4 + short), schema="illumina_1.3", batch_size=2
    )
    var batches = reader.device_batches[Fastq[e]](ctx)
    var saved = List[Fastq[e]]()
    for b in batches^:
        saved.append(b^)
    assert_equal(len(saved), 5)
    for i in range(5):
        var host = saved[i].copy_to_host(ctx)
        assert_equal(host.quality_offset(), Byte(64))
        assert_equal(String(host), input if i < 4 else short)
        assert_equal(len(saved[i].to_records(ctx)), 2 if i < 4 else 1)
    comptime if e != 0:
        var d = ctx.enqueue_create_buffer[.uint8](35)
        var h = ctx.enqueue_create_host_buffer[.uint8](35)
        var words = saved[0].sequence_buffer.copy()
        ctx.enqueue_function[
            _decode[e, ImmUntrackedOrigin, MutUntrackedOrigin]
        ](words, d, Int32(len(words)), Int32(35), grid_dim=1, block_dim=64)
        ctx.enqueue_copy(h, d)
        ctx.synchronize()
        assert_equal(String(from_utf8=h.as_span()), s + "TG")


def test_retention_and_device_decode() raises:
    with DeviceContext() as ctx:
        _roundtrip[Encoding.raw](ctx)
        _roundtrip[Encoding.dna2](ctx)
        _roundtrip[Encoding.dna2n](ctx)


def test_partial_layouts() raises:
    with DeviceContext() as ctx:
        var reader = FastqReader(
            MemoryReader(String("@a\nACGT\n+\nIIII\n") * 3), batch_size=1
        )
        var s_adapter = reader.device_batches[Seq[Encoding.dna2]](ctx)
        var s = s_adapter.next_batch()
        var q_adapter = reader.device_batches[Qual](ctx)
        var q = q_adapter.next_batch()
        var b_adapter = reader.device_batches[Both[Encoding.raw]](ctx)
        var b = b_adapter.next_batch()
        assert_equal(len(s.value().sequence_buffer), 2)
        assert_equal(len(q.value().qual_buffer), 4)
        assert_equal(len(b.value().sequence_buffer), 4)
        assert_equal(len(b.value().qual_buffer), 4)
        var h = ctx.enqueue_create_host_buffer[.int64](1)
        ctx.enqueue_copy(h, b.value().ends)
        ctx.synchronize()
        assert_equal(h[0], Int64(4))


def test_reused_slots_grow_independent_columns() raises:
    with DeviceContext() as ctx:
        var small = String("@a\nC\n+\nI\n")
        var name = String("@") + String("b") * 80 + "\nG\n+\nI\n"
        var bases = (
            String("@c\n")
            + String("N") * 65
            + "\n+\n"
            + String("I") * 65
            + "\n"
        )
        var data = small * 2 + name + bases + small * 2
        var reader = FastqReader(MemoryReader(data.copy()), batch_size=1)
        var batches = reader.device_batches[Fastq[Encoding.dna2n]](
            ctx, pinned_bytes=256
        )
        var result = String()
        while case .some(batch) = batches.next_batch():
            result += String(batch.copy_to_host(ctx))
            for i in range(2):
                assert_equal(batches._slots[i].allocated() <= 128, True)
        assert_equal(result, data)


def test_budget_retry() raises:
    with DeviceContext() as ctx:
        var r = FastqReader(MemoryReader("@a\nC\n+\nI\n@b\nTG\n+\nII\n"))
        # One byte of sequence plus eight bytes of endpoints per slot.
        var adapter = r.device_batches[Seq[Encoding.raw]](ctx, pinned_bytes=18)
        var first = adapter.next_batch()
        var dst = first.take()
        for _ in range(2):
            with assert_raises(contains="Record 2 requires 10"):
                _ = adapter.read_into(dst)
            assert_equal(dst.seq_len, Int64(1))
        adapter.increase_pinned_limit(20)
        assert_equal(adapter.read_into(dst), True)
        assert_equal(dst.seq_len, Int64(2))
        assert_equal(adapter.read_into(dst), False)
        assert_equal(dst.seq_len, Int64(2))


def test_terminal_prefix() raises:
    with DeviceContext() as ctx:
        var r = FastqReader(MemoryReader("@a\nC\n+\nI\n@b\nN\n+\nI\n"))
        var adapter = r.device_batches[Seq[Encoding.dna2]](ctx)
        var prefix = adapter.next_batch()
        assert_equal(prefix.value().num_records, 1)
        for _ in range(2):
            with assert_raises(contains="Unsupported base"):
                _ = adapter.next_batch()
        var invalid = FastqReader[MemoryReader, check_quality=True](
            MemoryReader("@r\nA\n+\n \n"), "sanger"
        )
        var seq = invalid.device_batches[Seq[Encoding.raw]](ctx)
        with assert_raises():
            _ = seq.next_batch()


def _retry[e: Int](ctx: DeviceContext) raises:
    var small = String("@a\nA\n+\nI\n")
    var large = (
        String("@long\n") + String("G") * 70 + "\n+\n" + String("I") * 70 + "\n"
    )
    var r = FastqReader(MemoryReader(small + large + small), batch_size=1)
    var a = r.device_batches[Fastq[e]](ctx)
    var first = a.next_batch()
    var dst = first.take()
    assert_equal(a._fill(), True)
    var pos = a._src[].reader.stream_position()
    # The name replacement fits. The second replacement must fail.
    for _ in range(2):
        with assert_raises(contains="Insufficient device memory"):
            _ = a._deliver(dst._buffers(), 4)
        assert_equal(a._ready, True)
        assert_equal(a._src[].reader.stream_position(), pos)
        assert_equal(String(dst.copy_to_host(ctx)), small)
    assert_equal(a.read_into(dst), True)
    assert_equal(String(dst.copy_to_host(ctx)), large)
    assert_equal(a.read_into(dst), True)
    assert_equal(String(dst.copy_to_host(ctx)), small)
    assert_equal(a.read_into(dst), False)


def test_device_retry() raises:
    with DeviceContext() as ctx:
        _retry[0](ctx)
        _retry[2](ctx)


@fieldwise_init
struct _Fragments(Reader):
    comptime requires_init = False
    var data: String
    var offset: Int

    def read_into(mut self, mut dst: Some[ByteSink]) raises:
        var n = min(
            3, min(dst.remaining(), self.data.byte_length() - self.offset)
        )
        dst.extend(self.data.as_bytes()[self.offset : self.offset + n])
        self.offset += n


def test_nonseekable_growth_and_retry() raises:
    with DeviceContext() as ctx:
        var row = String("@a\nACGT\n+\nIIII\n")
        var seq = String("G") * 33
        var big = String("@b\n") + seq + "\n+\n" + String("I") * 33
        var r = FastqReader[_Fragments](_Fragments(row + big, 0), capacity=8)
        # One DNA2 word pair plus one endpoint fits in a 16-byte slot.
        var adapter = r.device_batches[Seq[Encoding.dna2]](ctx, pinned_bytes=32)
        var prefix = adapter.next_batch()
        assert_equal(prefix.value().num_records, 1)
        var pos = adapter._src[].reader.source.offset
        for _ in range(2):
            with assert_raises(contains="requires 24"):
                _ = adapter.next_batch()
            assert_equal(adapter._src[].reader.source.offset, pos)
        adapter.increase_pinned_limit(48)
        var last = adapter.next_batch()
        assert_equal(last.value().seq_len, Int64(33))
        assert_equal(len(last.value().sequence_buffer), 4)
        assert_equal(Bool(adapter.next_batch()), False)


def test_late_parse_failure() raises:
    with DeviceContext() as ctx:
        var r = FastqReader(MemoryReader("@ok\nAC\n+\nII\n@truncated\n"))
        var batches = r.device_batches(ctx)
        var first = batches.next_batch()
        assert_equal(first.value().num_records, 1)
        with assert_raises(contains="Unexpected end"):
            _ = batches.next_batch()


def test_early_exit_and_retention() raises:
    with DeviceContext() as ctx:
        var input = String("@read\nTC\n+\nII\n")
        var r = FastqReader(MemoryReader(input * 4), batch_size=1)
        var retained = List[Fastq[Encoding.raw]]()
        for b in r.device_batches(ctx):
            retained.append(b^)
            if len(retained) == 3:
                break
        assert_equal(len(retained), 3)
        assert_equal(String(retained[0].copy_to_host(ctx)), input)
        assert_equal(String(r.next_record().value()), input)
        var empty = FastqReader(MemoryReader(""))
        var a = empty.device_batches(ctx)
        assert_equal(Bool(a.next_batch()), False)
        assert_equal(a._slots[0].allocated(), 0)


def test_incomplete_submission_is_terminal() raises:
    with DeviceContext() as ctx:
        var r = FastqReader(MemoryReader("@id\nAC\n+\nII\n"))
        var a = r.device_batches(ctx)
        _ = a._fill()
        # Force a sub-buffer range error after the endpoints were enqueued.
        a._slots[0].ids.storage = ctx.enqueue_create_host_buffer[.uint8](1)
        with assert_raises(contains="Invalid transfer range"):
            _ = a.next_batch()
        assert_equal(a._ready, False)
        assert_equal(Bool(a._terminal), True)
        with assert_raises(contains="Invalid transfer range"):
            _ = a.next_batch()


def _check_pack_blocks[e: Int](ctx: DeviceContext) raises:
    from blazeseq.fastq.staging import _PACK_BLOCK

    var input = String()
    for n in [_PACK_BLOCK - 1, 1, 33, 3 * _PACK_BLOCK + 7, _PACK_BLOCK, 17]:
        var seq = String("ACGT") * (n // 4)
        seq += String("N" if e == Encoding.dna2n else "C") * (n % 4)
        input += String("@r\n") + seq + "\n+\n" + String("I") * n + "\n"
    var reader = FastqReader(MemoryReader(input.copy()), batch_size=2)
    var batches = reader.device_batches[Fastq[e]](ctx)
    var output = String()
    while case .some(batch) = batches.next_batch():
        assert_equal(len(batches._scratch) < _PACK_BLOCK, True)
        output += String(batch.copy_to_host(ctx))
    assert_equal(output, input)


def test_packed_block_boundaries() raises:
    with DeviceContext() as ctx:
        _check_pack_blocks[Encoding.dna2](ctx)
        _check_pack_blocks[Encoding.dna2n](ctx)


def test_packed_prefix_before_error() raises:
    from blazeseq.fastq.staging import _PACK_BLOCK

    with DeviceContext() as ctx:
        var seq = String("ACGT") * (_PACK_BLOCK // 4)
        var row = (
            String("@r\n") + seq + "\n+\n" + String("I") * _PACK_BLOCK + "\n"
        )
        for invalid in ["@bad\nX\n+\nI\n", "!bad\nA\n+\nI\n"]:
            var r = FastqReader(MemoryReader(row + String(invalid)))
            var batches = r.device_batches[Fastq[Encoding.dna2n]](ctx)
            var first = batches.next_batch()
            assert_equal(String(first.value().copy_to_host(ctx)), row)
            with assert_raises():
                _ = batches.next_batch()


def test_growth_after_completed_blocks() raises:
    from blazeseq.fastq.staging import _PACK_BLOCK

    with DeviceContext() as ctx:
        var rows = String()
        for n in [2 * _PACK_BLOCK + 5, _PACK_BLOCK, 19, 1, 7, 33]:
            var seq = String("G") * (n - 1) + "N"
            rows += String("@r\n") + seq + "\n+\n" + String("I") * n + "\n"
        var reader = FastqReader(MemoryReader(rows.copy()), batch_size=2)
        var batches = reader.device_batches[Fastq[Encoding.dna2n]](ctx)
        var result = String()
        while case .some(batch) = batches.next_batch():
            result += String(batch.copy_to_host(ctx))
        assert_equal(result, rows)


def test_packed_scratch_across_batches() raises:
    with DeviceContext() as ctx:
        var data = String()
        for n in [33, 513, 15]:
            var seq = String("N") * n
            var row = String("@r\n") + seq + "\n+\n" + String("I") * n + "\n"
            data += row * 35
        var reader = FastqReader(MemoryReader(data.copy()), batch_size=35)
        var batches = reader.device_batches[Fastq[Encoding.dna2n]](ctx)
        var result = String()
        while case .some(batch) = batches.next_batch():
            result += String(batch.copy_to_host(ctx))
        assert_equal(result, data)


def test_flush_before_exact_size_growth() raises:
    with DeviceContext() as ctx:
        var data = String()
        var expected = String()
        for base in ["A", "C", "T", "G", "A"]:
            var seq = String(base) * 32
            data += String("@r\n") + seq + "\n+\n" + String("I") * 32 + "\n"
            expected += seq
        var reader = FastqReader(MemoryReader(data^))
        # Row three would cost 32 endpoint bytes + 64 live bases + 128
        # replacement bases. An exact replacement of 96 bytes would fit.
        var batches = reader.device_batches[Seq[Encoding.raw]](
            ctx, pinned_bytes=400
        )
        var host = ctx.enqueue_create_host_buffer[.uint8](160)
        var used = 0
        for rows in [2, 2, 1]:
            var item = batches.next_batch()
            var batch = item.take()
            assert_equal(batch.num_records, rows)
            ctx.enqueue_copy(
                host.create_sub_buffer[.uint8](used, rows * 32),
                batch.sequence_buffer,
            )
            used += rows * 32
            for i in range(2):
                assert_equal(batches._slots[i].allocated() <= 200, True)
        assert_equal(Bool(batches.next_batch()), False)
        ctx.synchronize()
        assert_equal(String(from_utf8=host.as_span()), expected)


def test_growth_peak_and_stream_order() raises:
    with DeviceContext() as ctx:
        # A second endpoint would require 9 old bytes + 16 new endpoint
        # bytes before the old endpoint buffer can be released.
        for limit in [24, 25]:
            var r = FastqReader(MemoryReader(String("@r\nA\n+\nI\n") * 6))
            var a = r.device_batches[Seq[Encoding.raw]](
                ctx, pinned_bytes=limit * 2
            )
            var seen = 0
            var h = ctx.enqueue_create_host_buffer[.uint8](6)
            while case .some(b) = a.next_batch():
                assert_equal(b.num_records, 1 if limit == 24 else 2)
                for i in range(2):
                    assert_equal(a._slots[i].allocated() <= limit, True)
                ctx.enqueue_copy(
                    h.create_sub_buffer[.uint8](seen, b.num_records),
                    b.sequence_buffer,
                )
                seen += b.num_records
            ctx.synchronize()
            assert_equal(seen, 6)
            assert_equal(String(from_utf8=h.as_span()), String("AAAAAA"))


def test_exception_after_upload() raises:
    with DeviceContext() as ctx:
        var r = FastqReader(
            MemoryReader(String("@r\nAC\n+\nII\n") * 3), batch_size=1
        )
        with assert_raises(contains="caller stopped"):
            for batch in r.device_batches(ctx):
                assert_equal(batch.num_records, 1)
                raise Error("caller stopped")
        assert_equal(String(r.next_record().value().sequence()), String("AC"))


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()


def test_solexa_device_roundtrip() raises:
    with DeviceContext() as ctx:
        var data = String("@r\nAC\n+\n;@\n")
        var reader = FastqReader(MemoryReader(data.copy()), schema="solexa")
        var batches = reader.device_batches[Fastq[Encoding.dna2n]](ctx)
        var pending = batches.next_batch()
        var device = pending.take()
        var expected: List[Byte] = [1, 3]
        var host = device.copy_to_host(ctx)
        assert_equal(host.get_record(0).phred_scores(), expected)
        var sync = host.to_device(ctx)
        var back = sync.copy_to_host(ctx)
        assert_equal(back.get_record(0).phred_scores(), expected)
        assert_equal(String(back), data)
