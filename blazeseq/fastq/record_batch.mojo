from blazeseq.fastq.storage import Store
from blazeseq.fastq.record import FastqRecord, FastqView
from blazeseq.byte_string import BString
from std.memory import Pointer, unsafe_memcpy
from max.gpu.host import DeviceContext, DeviceBuffer, HostBuffer
from std.collections.string import String

# Default max records per batch for parser.batches() / next_batch() and FastqBatch preallocation.
comptime DEFAULT_BATCH_SIZE = 4096


struct FastqBatch(Copyable, Deinitable, Sized, Writable):
    """Own reads in contiguous columns with shared quality encoding and per-read endpoints."""

    var _id_bytes: Store[Byte]
    var _sequence_bytes: Store[Byte]
    var _quality_bytes: Store[Byte]
    var _id_ends: Store[Int64]
    var _ends: Store[Int64]
    var _quality_offset: Byte
    var _is_solexa: Bool

    def __init__(
        out self,
        *,
        capacity: Int = DEFAULT_BATCH_SIZE,
        avg_id_length: Int = 64,
        avg_read_length: Int = 160,
        quality_offset: Byte = 33,
    ) raises:
        var width = max(8, max(avg_id_length, avg_read_length))
        if (
            min(capacity, min(avg_id_length, avg_read_length)) < 0
            or capacity > Int.max // width
        ):
            raise Error("Invalid batch allocation hints")
        self._id_bytes = Store[Byte](capacity * avg_id_length)
        self._sequence_bytes = Store[Byte](capacity * avg_read_length)
        self._quality_bytes = Store[Byte](capacity * avg_read_length)
        self._id_ends = Store[Int64](capacity)
        self._ends = Store[Int64](capacity)
        self._quality_offset = quality_offset
        self._is_solexa = False

    def __init__(out self, records: List[FastqRecord]) raises:
        if not len(records):
            raise Error("FastqBatch cannot be empty")
        self = Self(
            capacity=len(records), quality_offset=Byte(records[0]._phred_offset)
        )
        for record in records:
            self.add(record)

    def clear(mut self):
        """Discard all reads while retaining allocated storage for reuse."""
        self._id_bytes.used = 0
        self._sequence_bytes.used = 0
        self._quality_bytes.used = 0
        self._id_ends.used = 0
        self._ends.used = 0

    def add(mut self, record: FastqRecord) raises:
        """Append one read. Check sequence and quality lengths and the shared quality encoding."""
        self.add(record.view())

    def add(mut self, record: FastqView) raises:
        """Append one read. Check sequence and quality lengths and the shared quality encoding."""
        # Validate every row before touching lengths, capacities or endpoints.
        var id = record._id_bytes()
        var seq = record._sequence_bytes()
        var qual = record._quality_bytes()
        if len(seq) != len(qual):
            raise Error("Sequence and quality lengths differ")
        if record._phred_offset != self._quality_offset:
            raise Error("Quality offset mismatch")
        if (
            len(self) >= Int.max // 8
            or len(id) > Int.max - len(self._id_bytes)
            or len(record) > Int.max - len(self._sequence_bytes)
        ):
            raise Error("Batch size overflow")
        if len(self) and self._is_solexa != record._is_solexa:
            raise Error("Quality encoding mismatch")
        self._is_solexa = record._is_solexa
        self._id_bytes.extend(id)
        self._sequence_bytes.extend(seq)
        self._quality_bytes.extend(qual)
        self._id_ends.push(Int64(len(self._id_bytes)))
        self._ends.push(Int64(len(self._sequence_bytes)))

    def to_device(self, ctx: DeviceContext) raises -> DeviceFastqBatch:
        """Upload all batch buffers; the transfer completes before returning."""
        return upload_batch_to_device(self, ctx)

    def stage(self, ctx: DeviceContext) raises -> StagedFastqBatch:
        """Copy this batch into owned, pinned host buffers."""
        return stage_batch_to_host(self, ctx)

    def num_records(self) -> Int:
        """Return the number of reads currently stored."""
        return len(self._ends)

    def seq_len(self) -> Int:
        """Count bases across all reads, excluding any padding."""
        return len(self._sequence_bytes)

    def quality_offset(self) -> UInt8:
        """Return the offset used to interpret the quality bytes."""
        return self._quality_offset

    def __len__(self) -> Int:
        """Count reads in this batch."""
        return self.num_records()

    def write_repr_to(self, mut writer: Some[Writer]):
        writer.write(self.__repr__())

    def __repr__(self) -> String:
        return (
            "FastqBatch(records="
            + String(self.num_records())
            + ", quality_offset="
            + String(self._quality_offset)
            + ")"
        )

    def get_record(self, index: Int) raises -> FastqRecord:
        """Copy a read at a zero-based index. An invalid index raises an error."""
        return FastqRecord(self.get_ref(index))

    def get_ref(
        self, index: Int
    ) raises -> FastqView[
        origin=origin_of(
            self._id_bytes.span()[0],
            self._sequence_bytes.span()[0],
            self._quality_bytes.span()[0],
        )
    ]:
        """Borrow a read by zero-based index. Finish using it before modifying the batch."""
        if index < 0 or index >= len(self):
            raise Error("FastqBatch index out of range")
        return self._view(index)

    def _view(
        self, index: Int
    ) -> FastqView[
        origin=origin_of(
            self._id_bytes.span()[0],
            self._sequence_bytes.span()[0],
            self._quality_bytes.span()[0],
        )
    ]:
        var a = 0 if index == 0 else Int(self._id_ends[index - 1])
        var b = 0 if index == 0 else Int(self._ends[index - 1])
        var c = Int(self._id_ends[index])
        var d = Int(self._ends[index])
        var row = FastqView[
            origin=origin_of(
                self._id_bytes.span()[0],
                self._sequence_bytes.span()[0],
                self._quality_bytes.span()[0],
            )
        ](
            self._id_bytes.span()[a:c],
            self._sequence_bytes.span()[b:d],
            self._quality_bytes.span()[b:d],
            self._quality_offset,
        )
        row._is_solexa = self._is_solexa
        return row

    def to_records(self) raises -> List[FastqRecord]:
        """Materialize all reads independently. This allocates storage for every record."""
        var n = self.num_records()
        var out = List[FastqRecord](capacity=n)
        for i in range(n):
            out.append(self.get_record(i))
        return out^

    def write_to(self, mut writer: Some[Writer]):
        for i in range(self.num_records()):
            self._view(i).write_to(writer)


@fieldwise_init
struct DeviceFastqBatch(Deinitable, Movable):
    """Owned device buffers and metadata for a FASTQ structure-of-arrays batch.
    """

    var num_records: Int
    var seq_len: Int64
    var quality_offset: UInt8
    var is_solexa: Bool
    var total_id_bytes: Int64
    var qual_buffer: DeviceBuffer[.uint8]
    var sequence_buffer: DeviceBuffer[.uint8]
    var ends: DeviceBuffer[.int64]
    var id_buffer: DeviceBuffer[.uint8]
    var id_ends: DeviceBuffer[.int64]

    def copy_to_host(self, ctx: DeviceContext) raises -> FastqBatch:
        """Download buffers synchronously into a new owned CPU batch."""
        var staged = download_device_batch_to_staged(self, ctx)
        var batch = FastqBatch(quality_offset=self.quality_offset, capacity=0)
        batch._is_solexa = self.is_solexa
        batch._quality_bytes.extend(staged.quality_data.as_span())
        batch._ends.extend(staged.ends.as_span())
        batch._sequence_bytes.extend(staged.sequence_data.as_span())
        batch._id_bytes.extend(staged.id_data.as_span())
        batch._id_ends.extend(staged.id_ends.as_span())
        return batch^

    def to_records(self, ctx: DeviceContext) raises -> List[FastqRecord]:
        """Materialize all reads independently. This allocates storage for every record."""
        return self.copy_to_host(ctx).to_records()


@fieldwise_init
struct StagedFastqBatch:
    """Owned pinned host buffers, ready for a synchronized device upload."""

    var num_records: Int
    var total_seq_bytes: Int64
    var total_id_bytes: Int64
    var quality_offset: UInt8
    var is_solexa: Bool
    var quality_data: HostBuffer[.uint8]
    var sequence_data: HostBuffer[.uint8]
    var id_data: HostBuffer[.uint8]
    var ends: HostBuffer[.int64]
    var id_ends: HostBuffer[.int64]

    def to_device(deinit self, ctx: DeviceContext) raises -> DeviceFastqBatch:
        """Consume the staging buffers after a synchronized upload."""
        return move_staged_to_device(self^, ctx)


def download_device_batch_to_staged(
    device_batch: DeviceFastqBatch, ctx: DeviceContext
) raises -> StagedFastqBatch:
    """Download every device buffer and wait until host data is readable."""
    var n = device_batch.num_records
    var total_seq = device_batch.seq_len
    var total_id = device_batch.total_id_bytes
    var quality_data = ctx.enqueue_create_host_buffer[.uint8](Int(total_seq))
    var ends = ctx.enqueue_create_host_buffer[.int64](n)
    var sequence_data = ctx.enqueue_create_host_buffer[.uint8](Int(total_seq))
    var id_data = ctx.enqueue_create_host_buffer[.uint8](Int(total_id))
    var id_ends = ctx.enqueue_create_host_buffer[.int64](n)
    ctx.enqueue_copy(src_buf=device_batch.qual_buffer, dst_buf=quality_data)
    ctx.enqueue_copy(src_buf=device_batch.ends, dst_buf=ends)
    ctx.enqueue_copy(
        src_buf=device_batch.sequence_buffer, dst_buf=sequence_data
    )
    ctx.enqueue_copy(src_buf=device_batch.id_buffer, dst_buf=id_data)
    ctx.enqueue_copy(src_buf=device_batch.id_ends, dst_buf=id_ends)
    ctx.synchronize()
    return StagedFastqBatch(
        num_records=n,
        total_seq_bytes=total_seq,
        total_id_bytes=total_id,
        quality_offset=device_batch.quality_offset,
        is_solexa=device_batch.is_solexa,
        quality_data=quality_data,
        sequence_data=sequence_data,
        id_data=id_data,
        ends=ends,
        id_ends=id_ends,
    )


def stage_batch_to_host(
    batch: FastqBatch, ctx: DeviceContext
) raises -> StagedFastqBatch:
    """Copy a nonempty CPU batch into pinned host buffers, retaining metadata.
    """
    var n = batch.num_records()
    if n == 0:
        raise Error("Cannot transfer an empty FastqBatch")
    var total_bytes = batch.seq_len()
    var total_id_bytes = len(batch._id_bytes)
    var quality_data = ctx.enqueue_create_host_buffer[.uint8](total_bytes)
    var sequence_data = ctx.enqueue_create_host_buffer[.uint8](total_bytes)
    var id_data = ctx.enqueue_create_host_buffer[.uint8](total_id_bytes)
    var ends = ctx.enqueue_create_host_buffer[.int64](n)
    var id_ends = ctx.enqueue_create_host_buffer[.int64](n)
    ctx.synchronize()
    unsafe_memcpy(
        dest=quality_data.as_span().unsafe_ptr(),
        src=batch._quality_bytes.span().unsafe_ptr(),
        count=total_bytes,
    )
    unsafe_memcpy(
        dest=ends.as_span().unsafe_ptr(),
        src=batch._ends.span().unsafe_ptr(),
        count=n,
    )
    unsafe_memcpy(
        dest=sequence_data.as_span().unsafe_ptr(),
        src=batch._sequence_bytes.span().unsafe_ptr(),
        count=total_bytes,
    )
    unsafe_memcpy(
        dest=id_data.as_span().unsafe_ptr(),
        src=batch._id_bytes.span().unsafe_ptr(),
        count=total_id_bytes,
    )
    unsafe_memcpy(
        dest=id_ends.as_span().unsafe_ptr(),
        src=batch._id_ends.span().unsafe_ptr(),
        count=n,
    )
    return StagedFastqBatch(
        num_records=n,
        total_seq_bytes=Int64(total_bytes),
        total_id_bytes=Int64(total_id_bytes),
        quality_offset=batch.quality_offset(),
        is_solexa=batch._is_solexa,
        quality_data=quality_data,
        sequence_data=sequence_data,
        id_data=id_data,
        ends=ends,
        id_ends=id_ends,
    )


def move_staged_to_device(
    var staged: StagedFastqBatch, ctx: DeviceContext
) raises -> DeviceFastqBatch:
    """Consume staged buffers after uploading all data and synchronizing."""
    var quality_buffer = ctx.enqueue_create_buffer[.uint8](
        Int(staged.total_seq_bytes)
    )
    var ends_buffer = ctx.enqueue_create_buffer[.int64](staged.num_records)
    var sequence_buffer = ctx.enqueue_create_buffer[.uint8](
        Int(staged.total_seq_bytes)
    )
    var id_buffer = ctx.enqueue_create_buffer[.uint8](
        Int(staged.total_id_bytes)
    )
    var id_ends_buffer = ctx.enqueue_create_buffer[.int64](staged.num_records)
    ctx.enqueue_copy(src_buf=staged.quality_data, dst_buf=quality_buffer)
    ctx.enqueue_copy(src_buf=staged.ends, dst_buf=ends_buffer)
    ctx.enqueue_copy(src_buf=staged.sequence_data, dst_buf=sequence_buffer)
    ctx.enqueue_copy(src_buf=staged.id_data, dst_buf=id_buffer)
    ctx.enqueue_copy(src_buf=staged.id_ends, dst_buf=id_ends_buffer)
    ctx.synchronize()
    return DeviceFastqBatch(
        num_records=staged.num_records,
        seq_len=staged.total_seq_bytes,
        quality_offset=staged.quality_offset,
        is_solexa=staged.is_solexa,
        total_id_bytes=staged.total_id_bytes,
        qual_buffer=quality_buffer,
        sequence_buffer=sequence_buffer,
        ends=ends_buffer,
        id_buffer=id_buffer,
        id_ends=id_ends_buffer,
    )


def upload_batch_to_device(
    batch: FastqBatch, ctx: DeviceContext
) raises -> DeviceFastqBatch:
    """Stage and upload a nonempty CPU batch; return after transfer completion.
    """
    return move_staged_to_device(stage_batch_to_host(batch, ctx), ctx)
