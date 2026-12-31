"""Owned FASTQ records, device batches and synchronous staging."""

from std.collections.string import String
from std.memory import Pointer, unsafe_memcpy

from max.gpu.host import DeviceBuffer, DeviceContext, HostBuffer

from .device import _Buffers, _Layout, _Projection, _copy_live, _download
from .device_view import FastqBatchView, _FastqArg, _dtype
from .packed import (
    Encoding,
    PackedDnaView,
    _elements,
    _INVALID_BASE,
    _valid_dna,
)
from .record import FastqRecord, FastqView
from .staging import _Slot
from .storage import Store

# Default max records per batch for parser.batches() / next_batch() and FastqBatch preallocation.
comptime DEFAULT_BATCH_SIZE = 4096
"""Default FASTQ batch size in records."""
# Keep standalone raw batch annotations and the fieldwise constructor compatible.
comptime DeviceFastqBatch = Fastq[Encoding.raw]
"""Alias for `Fastq[Encoding.raw]` with identifiers, raw bases and quality
bytes.
"""


struct FastqBatch(Copyable, Deinitable, Sized, Writable):
    """Own a batch of reads in contiguous host columns.

    With 1,025 reads and a limit of 1,024, the last successful refill contains
    one read. The next refill returns False and leaves that read in place. Use
    the return value to stop.

    Indexing and iteration borrow rows until the batch changes. Use
    `get_record()` for an independent copy. Refill the same batch to reuse
    its allocations.

    ```mojo
    from blazeseq import FastqReader, FastqBatch

    var reader = FastqReader("reads.fq")
    var batch = FastqBatch()
    while reader.read_into(batch, 1024):
        print(len(batch), batch.seq_len())
    ```
    """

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
        """Reserve initial storage in reads and estimated bytes per field per
        read. These estimates do not set a maximum batch size. Set
        `quality_offset=64` before adding Phred+64 or Solexa reads to an
        empty batch. The default offset is 33.
        """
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
        """Copy a nonempty list of records into contiguous columns. Empty
        input or incompatible quality encodings raise an error.
        """
        if not len(records):
            raise Error("FastqBatch cannot be empty")
        self = Self(
            capacity=len(records), quality_offset=Byte(records[0]._phred_offset)
        )
        for record in records:
            self.add(record)

    def clear(mut self):
        """Remove all rows and keep allocations for reuse. Finish borrowed access
        first or retain a copy with `get_record()`. The configured quality
        offset is preserved.
        """
        self._id_bytes.used = 0
        self._sequence_bytes.used = 0
        self._quality_bytes.used = 0
        self._id_ends.used = 0
        self._ends.used = 0

    def add(mut self, record: FastqRecord) raises:
        """Copy an owned read. Its sequence and quality lengths must agree and its
        encoding must match the batch’s other reads.
        """
        self.add(record.view())

    def add(mut self, record: FastqView) raises:
        """Copy a borrowed read before advancing its source. Mismatched field
        lengths or an incompatible batch quality encoding raise.
        """
        # Validate every row before touching lengths, capacities or endpoints.
        var id = record._id_bytes()
        var seq = record._sequence_bytes()
        var qual = record._quality_bytes()
        if len(seq) != len(qual):
            raise Error(
                "Sequence and quality lengths differ. "
                "Supply one encoded quality byte per base."
            )
        if record._phred_offset != self._quality_offset:
            raise Error(
                "Quality offset mismatch. Batch expects ",
                Int(self._quality_offset),
                ", read uses ",
                Int(record._phred_offset),
                ". Start a new batch with the matching quality_offset.",
            )
        if (
            len(self) >= Int.max // 8
            or len(id) > Int.max - len(self._id_bytes)
            or len(record) > Int.max - len(self._sequence_bytes)
        ):
            raise Error("Batch size overflow")
        if len(self) and self._is_solexa != record._is_solexa:
            raise Error(
                "Quality encoding mismatch. "
                "Keep Solexa and Phred scores in separate batches."
            )
        self._is_solexa = record._is_solexa
        self._id_bytes.extend(id)
        self._sequence_bytes.extend(seq)
        self._quality_bytes.extend(qual)
        self._id_ends.push(Int64(len(self._id_bytes)))
        self._ends.push(Int64(len(self._sequence_bytes)))

    def to_device(self, ctx: DeviceContext) raises -> DeviceFastqBatch:
        """Upload all three FASTQ fields and wait for the transfer.

        Use this overload when you already have a host batch and need the
        identifiers on the device. To omit fields, select a layout such as
        `to_device[Seq[Encoding.raw]](ctx)`. For file input that goes straight
        to the GPU, start with `FastqReader.device_batches()`.

        Args:
            ctx: Device context for allocation and transfer.

        Returns:
            An independent `DeviceFastqBatch` with raw, unpacked sequences.

        Raises:
            Error: An empty batch cannot be uploaded. Staging and device
                transfers can also fail.

        ```mojo
        from blazeseq import FastqReader
        from max.gpu.host import DeviceContext

        var reader = FastqReader("reads.fq")
        with DeviceContext() as ctx:
            if case .some(batch) = reader.next_batch():
                var device = batch.to_device(ctx)
                print(len(device), device.seq_len)
        ```
        """
        return upload_batch_to_device(self, ctx)

    def to_device[B: _Layout](self, ctx: DeviceContext) raises -> B:
        """Upload selected columns and wait until they are ready on the device.

        Use Seq for bases, Qual for encoded qualities or Both to omit IDs.
        The default overload uploads all fields. Empty batches and unsupported
        bases for a packed encoding raise an error. Downloading packed columns
        keeps their encoding. Index a packed read to decode an ASCII base.

        ```mojo
        from blazeseq import FastqReader, Seq, Encoding
        from max.gpu.host import DeviceContext

        var ctx = DeviceContext()
        var reader = FastqReader("reads.fastq")
        if case .some(batch) = reader.next_batch():
            var gpu = batch.to_device[Seq[Encoding.dna2n]](ctx)
            var host = gpu.copy_columns_to_host(ctx)
            if len(host[0]):
                print(host[0][0])
        ```
        """
        comptime assert (
            Encoding.raw <= B.encoding <= Encoding.dna2n
        ), "Invalid DNA encoding"
        if not len(self):
            raise Error("Cannot transfer an empty FastqBatch")
        comptime if B.encoding != Encoding.raw:
            if not _valid_dna[B.encoding](self._sequence_bytes.span()):
                raise Error(_INVALID_BASE)
        # Reserve the exact batch once. Share the stream's packed-block
        # writer and preserve read boundaries across partially filled words.
        var slot = _Slot[B](ctx)
        if not slot._grow_columns(
            ctx, Int.max, len(self), self.seq_len(), len(self._id_bytes)
        ):
            raise Error("FASTQ staging size overflow")
        var scratch = List[Byte]()
        for row in self:
            slot.insert(row, scratch)
        slot.pack(scratch)
        var columns = _Buffers[B.encoding]()
        slot.prepare(ctx, columns, Int(ctx.get_memory_info()[0]))
        slot.upload(ctx, columns)
        slot.wait()
        return B(
            columns^,
            slot.rows,
            slot.bases,
            slot.names,
            self._quality_offset,
            self._is_solexa,
        )

    def stage(self, ctx: DeviceContext) raises -> StagedFastqBatch:
        """Copy a nonempty batch into owned pinned host buffers.

        Stage separately when preparing host data ahead of upload. The original
        batch can then be reused. Calling `staged^.to_device(ctx)` consumes the
        staging owner. Use `to_device(ctx)` directly for an immediate upload.
        """
        return stage_batch_to_host(self, ctx)

    def num_records(self) -> Int:
        """Count populated rows, excluding reserved capacity."""
        return len(self._ends)

    def seq_len(self) -> Int:
        """Count bases across all reads in the batch."""
        return len(self._sequence_bytes)

    def quality_offset(self) -> UInt8:
        """Return the ASCII offset shared by the quality column."""
        return self._quality_offset

    def __len__(self) -> Int:
        """Count reads in the batch."""
        return self.num_records()

    def write_repr_to(self, mut writer: Some[Writer]):
        """Write a summary including record count and quality offset."""
        writer.write(self.__repr__())

    def __repr__(self) -> String:
        """Return a diagnostic summary of the batch."""
        return (
            "FastqBatch(records="
            + String(self.num_records())
            + ", quality_offset="
            + String(self._quality_offset)
            + ")"
        )

    def __getitem__(self, i: Int) raises -> type_of(self._view(0)):
        """Borrow a zero-based row until the batch changes. Out-of-range indices
        raise. Use `get_record()` for an independent copy.
        """
        return self.get_ref(i)

    def __iter__(ref[_] self) -> _FastqRows[origin_of(self)]:
        """Borrow each row in input order without allocating records."""
        return _FastqRows(Pointer(to=self), 0)

    def get_record(self, index: Int) raises -> FastqRecord:
        """Copy one read so it survives a batch refill.

        Use `batch[index]` to inspect a row without allocating. Copy just the
        rows you need to keep instead of converting the entire batch with
        `to_records()`.

        Args:
            index: Zero-based row number.

        Returns:
            An owned FASTQ record independent of the batch.

        Raises:
            Error: The index is negative or outside the live rows.

        ```mojo
        from blazeseq import FastqReader

        var reader = FastqReader("reads.fq")
        if case .some(var batch) = reader.next_batch():
            var first = batch.get_record(0)
            batch.clear()
            print(first.id())
        ```
        """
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
        """Borrow a zero-based row until the batch changes. An invalid index
        raises an error.
        """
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
        """Copy every row into an independent record in input order."""
        var n = self.num_records()
        var out = List[FastqRecord](capacity=n)
        for i in range(n):
            out.append(self.get_record(i))
        return out^

    def write_to(self, mut writer: Some[Writer]):
        """Write all rows as four-line FASTQ records in input order."""
        for i in range(self.num_records()):
            self._view(i).write_to(writer)


@fieldwise_init
struct Fastq[e: Int = Encoding.raw](_Layout):
    """Keep identifiers, sequences and encoded qualities together on the device.

    Use `copy_columns_to_host()` to download selected columns with packed bases
    preserved. Use `copy_to_host()` for a complete FastqBatch with unpacked
    bases, or `to_records()` for independent records. Projected uploads omit
    identifiers and cannot reconstruct them.
    """

    comptime View = FastqBatchView[Self.e]
    """Kernel argument type borrowing the selected columns."""
    comptime encoding = Self.e
    """Compile-time sequence representation for this layout."""
    comptime has_seq = True
    """Whether the layout includes sequence data."""
    comptime has_qual = True
    """Whether the layout includes quality scores."""
    comptime has_ids = True
    """Whether the layout includes identifiers."""
    var num_records: Int
    """Live row count, excluding unused capacity."""
    var seq_len: Int64
    """Total number of base positions across live rows."""
    var quality_offset: Byte
    """ASCII offset for the encoded quality bytes."""
    var is_solexa: Bool
    """Whether the quality column uses Solexa log odds."""
    var total_id_bytes: Int64
    """Total identifier bytes across all reads."""
    var qual_buffer: DeviceBuffer[.uint8]
    """Contiguous encoded quality bytes in device memory."""
    var sequence_buffer: DeviceBuffer[_dtype[Self.encoding]]
    """Contiguous device sequence storage in the selected encoding."""
    var ends: DeviceBuffer[.int64]
    """Exclusive cumulative row ends in base positions."""
    var id_buffer: DeviceBuffer[.uint8]
    """Concatenated identifier bytes in device memory."""
    var id_ends: DeviceBuffer[.int64]
    """Exclusive cumulative byte ends in the identifier column."""

    def __init__(
        out self,
        var columns: _Buffers[Self.encoding],
        rows: Int,
        bases: Int,
        ids: Int,
        offset: Byte,
        is_solexa: Bool,
    ):
        """Take the selected device buffers and record their live row and
        base counts. Use FastqBatch.to_device() for normal uploads.
        """
        self.num_records = rows
        self.seq_len = Int64(bases)
        self.quality_offset = offset
        self.is_solexa = is_solexa
        self.total_id_bytes = Int64(ids)
        self.ends = columns.ends.take()
        self.sequence_buffer = columns.sequence.take()
        self.qual_buffer = columns.quality.take()
        self.id_buffer = columns.ids.take()
        self.id_ends = columns.id_ends.take()

    def __len__(self) -> Int:
        """Count reads, independent of how many bases each contains."""
        return self.num_records

    def view(
        self,
    ) raises -> _FastqArg[
        Self.e,
        origin_of(self.sequence_buffer),
        origin_of(self.ends),
        origin_of(self.qual_buffer),
        origin_of(self.id_buffer),
        origin_of(self.id_ends),
    ]:
        """Borrow live columns for a kernel launch on the upload stream."""
        return _FastqArg[
            Self.e,
            origin_of(self.sequence_buffer),
            origin_of(self.ends),
            origin_of(self.qual_buffer),
            origin_of(self.id_buffer),
            origin_of(self.id_ends),
        ](
            self.sequence_buffer.device_ptr(),
            self.seq_len,
            self.ends.device_ptr(),
            Int64(self.num_records),
            self.quality_offset,
            self.is_solexa,
            self.qual_buffer.device_ptr(),
            self.id_buffer.device_ptr(),
            self.id_ends.device_ptr(),
            self.total_id_bytes,
        )

    def copy_columns_to_host[
        P: _Projection
    ](self, ctx: DeviceContext) raises -> P.Host:
        """Download selected columns and wait until the host can read them.

        Choose this when you only need bases or qualities. Identifiers stay
        on the device. For full rows with identifiers, use `copy_to_host()`.

        Parameters:
            P: `Seq`, `Qual` or `Both` projection. A sequence projection
                must match the device batch’s encoding at compile time.

        Args:
            ctx: Context ordering the download after earlier writes.

        Returns:
            Host columns in read order. Packed bases stay packed.

        Raises:
            Error: Host allocation, transfer or synchronization fails.

        ```mojo
        from blazeseq import FastqReader, Qual
        from max.gpu.host import DeviceContext

        var reader = FastqReader("reads.fq")
        with DeviceContext() as ctx:
            var stream = reader.device_batches(ctx)
            if case .some(batch) = stream.next_batch():
                var qualities = batch.copy_columns_to_host[Qual](ctx)
                print(qualities.quality_offset, len(qualities[0]))
        ```
        """
        return _download[P](
            ctx,
            self._buffers(),
            self.num_records,
            self.seq_len,
            self.quality_offset,
            self.is_solexa,
        )

    def _buffers(self) -> _Buffers[Self.encoding]:
        var out = _Buffers[Self.encoding]()
        out.ends = self.ends.copy()
        out.sequence = self.sequence_buffer.copy()
        out.quality = self.qual_buffer.copy()
        out.ids = self.id_buffer.copy()
        out.id_ends = self.id_ends.copy()
        return out^

    def copy_to_host(self, ctx: DeviceContext) raises -> FastqBatch:
        """Rebuild a complete host batch, unpacking bases if needed.

        This synchronizes the context. The returned batch owns its storage,
        so it can outlive the device buffers. Indexing the host batch still
        borrows a row. Use `get_record()` to keep just that row.

        Args:
            ctx: Context used to download the live rows.

        Returns:
            A `FastqBatch` with identifiers, sequences and encoded qualities.

        Raises:
            Error: Allocation, transfer or synchronization fails.

        ```mojo
        from blazeseq import FastqReader
        from max.gpu.host import DeviceContext

        var reader = FastqReader("reads.fq")
        with DeviceContext() as ctx:
            var stream = reader.device_batches(ctx)
            if case .some(batch) = stream.next_batch():
                var host = batch.copy_to_host(ctx)
                print(host[0].id(), host[0].sequence())
        ```
        """
        var n = self.num_records
        var bases = Int(self.seq_len)
        var ids = Int(self.total_id_bytes)
        var seq = ctx.enqueue_create_host_buffer[_dtype[Self.e]](
            _elements[Self.e](bases)
        )
        var qual = ctx.enqueue_create_host_buffer[.uint8](bases)
        var names = ctx.enqueue_create_host_buffer[.uint8](ids)
        var ends = ctx.enqueue_create_host_buffer[.int64](n)
        var id_ends = ctx.enqueue_create_host_buffer[.int64](n)
        try:
            _copy_live(ctx, seq, self.sequence_buffer)
            _copy_live(ctx, qual, self.qual_buffer)
            _copy_live(ctx, names, self.id_buffer)
            _copy_live(ctx, ends, self.ends)
            _copy_live(ctx, id_ends, self.id_ends)
        finally:
            ctx.synchronize()
        var out = FastqBatch(capacity=0, quality_offset=self.quality_offset)
        out._is_solexa = self.is_solexa
        out._id_bytes.extend(names.as_span())
        out._id_ends.extend(id_ends.as_span())
        out._quality_bytes.extend(qual.as_span())
        out._ends.extend(ends.as_span())
        comptime if Self.e == Encoding.raw:
            out._sequence_bytes.extend(
                rebind[HostBuffer[.uint8]](seq).as_span()
            )
        else:
            var packed = rebind[HostBuffer[.uint32]](seq)
            var view = PackedDnaView[Self.e, _](packed.as_span(), bases)
            for i in range(bases):
                out._sequence_bytes.push(view[i])
        return out^

    def to_records(self, ctx: DeviceContext) raises -> List[FastqRecord]:
        """Download every field, unpack bases and allocate independent host
        records. Use `copy_to_host()` for one columnar batch.
        """
        return self.copy_to_host(ctx).to_records()


@fieldwise_init
struct StagedFastqBatch:
    """Own pinned copies of the FASTQ columns. Calling `to_device()` consumes this
    staging owner and waits for upload completion.
    """

    var num_records: Int
    """Live row count, excluding unused capacity."""
    var total_seq_bytes: Int64
    """Total raw sequence bytes across all reads."""
    var total_id_bytes: Int64
    """Total identifier bytes across all reads."""
    var quality_offset: UInt8
    """ASCII offset for the encoded quality bytes."""
    var is_solexa: Bool
    """Whether the quality column uses Solexa log odds."""
    var quality_data: HostBuffer[.uint8]
    """Staged quality bytes in host memory."""
    var sequence_data: HostBuffer[.uint8]
    """Staged sequence bytes in host memory."""
    var id_data: HostBuffer[.uint8]
    """Staged identifier bytes in host memory."""
    var ends: HostBuffer[.int64]
    """Exclusive cumulative row ends in base positions."""
    var id_ends: HostBuffer[.int64]
    """Exclusive cumulative byte ends in the identifier column."""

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
    try:
        _copy_live(ctx, quality_data, device_batch.qual_buffer)
        _copy_live(ctx, ends, device_batch.ends)
        _copy_live(ctx, sequence_data, device_batch.sequence_buffer)
        _copy_live(ctx, id_data, device_batch.id_buffer)
        _copy_live(ctx, id_ends, device_batch.id_ends)
    finally:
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
    """Copy a nonempty batch and its encoding metadata into pinned host storage.
    Use `batch.stage(ctx)` for the method form.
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
    try:
        ctx.enqueue_copy(src_buf=staged.quality_data, dst_buf=quality_buffer)
        ctx.enqueue_copy(src_buf=staged.ends, dst_buf=ends_buffer)
        ctx.enqueue_copy(src_buf=staged.sequence_data, dst_buf=sequence_buffer)
        ctx.enqueue_copy(src_buf=staged.id_data, dst_buf=id_buffer)
        ctx.enqueue_copy(src_buf=staged.id_ends, dst_buf=id_ends_buffer)
    finally:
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


@fieldwise_init
struct _FastqRows[o: ImmOrigin](Movable):
    var batch: Pointer[FastqBatch, Self.o]
    var i: Int

    def __next__(
        mut self,
    ) raises StopIteration -> type_of(self.batch[]._view(0)):
        """Return the next borrowed row or raise StopIteration at the end."""
        if self.i == len(self.batch[]):
            raise StopIteration()
        self.i += 1
        return self.batch[]._view(self.i - 1)
