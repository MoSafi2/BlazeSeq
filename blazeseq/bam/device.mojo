"""Synchronized transport for native BAM records and their byte offsets."""

from max.gpu.host import DeviceBuffer, DeviceContext, HostBuffer
from .batch import BamBatch
from .encoded import BamBatchView


@fieldwise_init
struct _Spare(Movable):
    var data: DeviceBuffer[.uint8]
    var offsets: DeviceBuffer[.int64]


struct DeviceBamBatch(Movable):
    """Owned device buffers. Numeric reference IDs use the source dictionary."""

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
        """Return readable pinned storage. Use view() to check framing."""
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
    """Pinned storage for complete records with N + 1 byte offsets."""

    var data: HostBuffer[.uint8]
    """Contiguous encoded BAM records including their length prefixes."""
    var offsets: HostBuffer[.int64]
    """Byte boundaries for each row, including a final exclusive end offset."""

    def __init__(out self, batch: BamBatch, ctx: DeviceContext) raises:
        """Stage a batch without decoding it or completing deferred checks."""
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
        """Check boundaries, then borrow the pinned records."""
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
