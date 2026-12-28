"""Differential checks for device fields, including physical and CG CIGARs."""
from blazeseq import BamReader, BamView, DeviceBamBatchView, DeviceBamView
from max.gpu import global_idx
from max.gpu.host import DeviceContext
from std.testing import assert_equal, assert_true

comptime ROOT = "tests/test_data/alignment/"


def _mix(mut h: UInt64, x: Int):
    h = (h * 257) ^ UInt64(x)


def _host(row: BamView) raises -> UInt64:
    var h = UInt64(1)
    _mix(h, Int(row.flags().bits))
    _mix(h, Int(row.mapping_quality().or_else(255)))
    _mix(h, row.reference_id().or_else(-1))
    _mix(h, row.start().or_else(-1))
    _mix(h, row.mate_reference_id().or_else(-1))
    _mix(h, row.mate_start().or_else(-1))
    _mix(h, row.template_length())
    for c in row.qname().as_bytes():
        _mix(h, Int(c))
    for base in row.sequence():
        _mix(h, Int(base))
    for score in row.quality():
        _mix(h, Int(score))
    for op in row.cigar():
        _mix(h, Int(op.kind.code))
        _mix(h, op.length)
    for c in row.raw_tags():
        _mix(h, Int(c))
    if case .some(tag) = row.tag("NM"):
        _mix(h, tag.as_int())
    return h


def _device(row: DeviceBamView, refs: Int) -> UInt64:
    if not row.valid_coordinates(refs):
        return 0
    var h = UInt64(1)
    _mix(h, Int(row.flags().bits))
    _mix(h, Int(row.mapping_quality().or_else(255)))
    _mix(h, row.reference_id())
    _mix(h, row.start())
    _mix(h, row.mate_reference_id())
    _mix(h, row.mate_start())
    _mix(h, row.template_length())
    guard case .some(name) = row.qname() else:
        return 0
    for i in range(len(name)):
        _mix(h, Int(name[i]))
    var bases = row.sequence()
    for i in range(len(bases)):
        _mix(h, Int(bases[i]))
    guard case .some(scores) = row.quality() else:
        return 0
    for i in range(len(scores)):
        _mix(h, Int(scores[i]))
    guard case .some(ops) = row.cigar() else:
        return 0
    for i in range(len(ops)):
        _mix(h, Int(ops[i].kind.code))
        _mix(h, ops[i].length)
    var raw = row.raw_tags()
    for i in range(len(raw)):
        _mix(h, Int(raw[i]))
    guard case .some(tag) = row.tag(78, 77) else:
        return 0
    if tag.found():
        _mix(h, tag.as_int().or_else(-1))
    return h


def _check[
    o: MutOrigin
](
    data: ImmPointer[Byte, ImmUntrackedOrigin],
    offsets: ImmPointer[Int64, ImmUntrackedOrigin],
    size: Int64,
    count: Int64,
    refs: Int64,
    result: MutPointer[UInt64, o],
):
    var i = global_idx.x
    if i < Int(count):
        var batch = DeviceBamBatchView(
            Span(unsafe_ptr=data, length=Int(size)),
            Span(unsafe_ptr=offsets, length=Int(count) + 1),
        )
        guard case .some(row) = batch.row(i) else:
            result[unsafe_offset=i] = 0
            return
        result[unsafe_offset=i] = _device(row, Int(refs))


def test_device_fields() raises:
    with DeviceContext() as ctx:
        for name in ["reads.bam", "long.bam", "edges.bam", "indexed.bam"]:
            var path = String(ROOT) + name
            var reader = BamReader(path)
            var stream = BamReader(path).device_batches(
                ctx, max_records=3, pinned_bytes=2097152
            )
            var refs = reader.header().reference_count()
            while case .some(var batch) = stream.next_batch():
                var n = batch.num_records
                var results = ctx.enqueue_create_buffer[.uint64](n)
                var copied = ctx.enqueue_create_host_buffer[.uint64](n)
                ctx.enqueue_function[_check[MutUntrackedOrigin]](
                    batch.data,
                    batch.offsets,
                    Int64(batch.num_bytes),
                    Int64(n),
                    Int64(refs),
                    results,
                    grid_dim=1,
                    block_dim=32,
                )
                ctx.enqueue_copy(copied, results)
                ctx.synchronize()
                for i in range(n):
                    var row = reader.next_view()
                    assert_equal(copied[i], _host(row.value()))
            assert_true(not reader.next_view())


def main() raises:
    test_device_fields()
