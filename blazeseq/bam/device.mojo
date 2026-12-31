"""Synchronized transport for native BAM records and their byte offsets."""

from max.gpu.host import DeviceBuffer, DeviceContext, HostBuffer
from .batch import BamBatch
from .encoded import BamBatchView


@fieldwise_init
struct _Spare(Movable):
    var data: DeviceBuffer[.uint8]
    var offsets: DeviceBuffer[.int64]


struct DeviceBamBatch(Movable):
    """Own encoded BAM records and byte boundaries on the device.

    Use num_records and num_bytes for the live prefix. A reused buffer can
    have spare capacity. Keep the source reference dictionary for resolving
    IDs after download. Call `copy_to_host(ctx)` and then `view()` on the
    staging owner to check framing before accessing rows.
    """

    var data: DeviceBuffer[.uint8]
    """Contiguous encoded BAM records including their length prefixes."""
    var offsets: DeviceBuffer[.int64]
    """Byte boundaries for each row, including a final exclusive end offset."""

    var num_records: Int
    """Number of live alignments, excluding spare capacity."""
    var num_bytes: Int
    """Number of live encoded bytes, excluding spare capacity."""
    # Keep speculative uploads separate from the last published device rows.
    var _spare: Optional[_Spare]

    def __init__(
        out self,
        var data: DeviceBuffer[.uint8],
        var offsets: DeviceBuffer[.int64],
    ):
        """Take device storage containing encoded records and their byte
        boundaries.
        """
        self._spare = None
        self.num_bytes = len(data)
        self.num_records = len(offsets) - 1
        self.data = data^
        self.offsets = offsets^

    def copy_to_host(self, ctx: DeviceContext) raises -> StagedBamBatch:
        """Download the live BAM bytes and row boundaries to pinned host memory.

        The transfer completes before return. Call `view()` on the result to
        check framing and borrow the rows. Keep the staging object alive
        while using that view. Field decoding remains separate.

        Args:
            ctx: Context that orders the download after device writes.

        Returns:
            A `StagedBamBatch` containing encoded BAM records in device order.

        Raises:
            Error: The live counts exceed the buffers or the transfer fails.

        ```mojo
        from blazeseq import BamReader
        from max.gpu.host import DeviceContext

        var reader = BamReader("reads.bam")
        with DeviceContext() as ctx:
            var stream = reader^.device_batches(ctx)
            if case .some(batch) = stream.next_batch():
                var host = batch.copy_to_host(ctx)
                var rows = host.view()
                print(len(rows), len(rows.encoded_record(0)))
        ```
        """
        self._check_extents()
        var host = StagedBamBatch(
            ctx.enqueue_create_host_buffer[.uint8](self.num_bytes),
            ctx.enqueue_create_host_buffer[.int64](self.num_records + 1),
        )
        self._download(ctx, host)
        return host^

    def _check_extents(self) raises:
        if (
            self.num_bytes < 0
            or self.num_bytes > len(self.data)
            or self.num_records < 0
            or self.num_records >= len(self.offsets)
        ):
            raise Error("Invalid device BAM batch extent")

    def _download(self, ctx: DeviceContext, mut host: StagedBamBatch) raises:
        self._enqueue_download(ctx, host)
        ctx.synchronize()

    def _enqueue_download(
        self, ctx: DeviceContext, mut host: StagedBamBatch
    ) raises:
        # Keep both pinned buffers alive through a partially submitted copy.
        var n = self.num_records + 1
        try:
            if self.num_bytes:
                ctx.enqueue_copy(
                    host.data.create_sub_buffer[.uint8](0, self.num_bytes),
                    self.data.create_sub_buffer[.uint8](0, self.num_bytes),
                )
            ctx.enqueue_copy(
                host.offsets.create_sub_buffer[.int64](0, n),
                self.offsets.create_sub_buffer[.int64](0, n),
            )
        except err:
            ctx.synchronize()
            raise err^


@fieldwise_init
struct StagedBamBatch(Movable):
    """Keep complete encoded records in pinned host memory. N records use N + 1
    offsets, including the exclusive end.
    """

    var data: HostBuffer[.uint8]
    """Contiguous encoded BAM records including their length prefixes."""
    var offsets: HostBuffer[.int64]
    """Byte boundaries for each row, including a final exclusive end offset."""

    def __init__(out self, batch: BamBatch, ctx: DeviceContext) raises:
        """Copy native bytes and offsets into pinned memory. Deferred field errors
        remain possible after staging.
        """
        var data = ctx.enqueue_create_host_buffer[.uint8](batch.encoded_size())
        var offsets = ctx.enqueue_create_host_buffer[.int64](len(batch) + 1)
        ctx.synchronize()
        batch.copy_encoded_into(data.as_span(), offsets.as_span())
        self.data = data^
        self.offsets = offsets^

    def view(
        self,
    ) raises -> type_of(
        BamBatchView(self.data.as_span(), self.offsets.as_span())
    ):
        """Check framing and borrow the pinned records. Keep the staging owner
        alive and validate fields separately.
        """
        return BamBatchView(self.data.as_span(), self.offsets.as_span())

    def to_device(self, ctx: DeviceContext) raises -> DeviceBamBatch:
        """Upload on the supplied context and wait for both copies."""
        var data = ctx.enqueue_create_buffer[.uint8](len(self.data))
        var offsets = ctx.enqueue_create_buffer[.int64](len(self.offsets))
        try:
            ctx.enqueue_copy(data, self.data)
            ctx.enqueue_copy(offsets, self.offsets)
        except err:
            ctx.synchronize()
            raise err^
        ctx.synchronize()
        return DeviceBamBatch(data^, offsets^)
