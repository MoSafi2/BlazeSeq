"""Typed FASTQ projections and live column transfers."""

from max.gpu.host import DeviceBuffer, DeviceContext, HostBuffer

from .device_view import (
    BothView,
    QualView,
    SeqView,
    _BothArg,
    _QualArg,
    _SeqArg,
    _dtype,
)
from .host_columns import HostBoth, HostQual, HostSeq
from .packed import Encoding, _elements


trait _Layout(Deinitable, Movable, Sized):
    comptime encoding: Int
    comptime has_seq: Bool
    comptime has_qual: Bool
    comptime has_ids: Bool

    def _buffers(self) -> _Buffers[Self.encoding]:
        ...

    def __init__(
        out self,
        var columns: _Buffers[Self.encoding],
        rows: Int,
        bases: Int,
        ids: Int,
        offset: Byte,
        is_solexa: Bool,
    ):
        ...


trait _Projection(_Layout):
    comptime Host: Movable

    @staticmethod
    def _from_host(
        var seq: Optional[HostBuffer[_dtype[Self.encoding]]],
        var qual: Optional[HostBuffer[.uint8]],
        var ends: HostBuffer[.int64],
        bases: Int64,
        offset: Byte,
        solexa: Bool,
    ) -> Self.Host:
        ...


struct _Buffers[e: Int](Movable):
    """Temporary MAX handles used while preparing a transactional resize."""

    var sequence: Optional[DeviceBuffer[_dtype[Self.e]]]
    var quality: Optional[DeviceBuffer[.uint8]]
    var ids: Optional[DeviceBuffer[.uint8]]
    var ends: Optional[DeviceBuffer[.int64]]
    var id_ends: Optional[DeviceBuffer[.int64]]

    def __init__(out self):
        self.sequence = None
        self.quality = None
        self.ids = None
        self.ends = None
        self.id_ends = None


struct Seq[e: Int = Encoding.raw](_Projection):
    """Upload sequences alone. Row endpoints count logical bases even when storage
    is packed. Choose Both when qualities are also needed.
    """

    comptime View = SeqView[Self.e]
    """Kernel argument type borrowing the selected columns."""
    comptime Host = HostSeq[Self.e]
    """Host representation for a download of these columns."""
    comptime encoding = Self.e
    """Compile-time sequence representation for this layout."""
    comptime has_seq = True
    """Whether the layout includes sequence data."""
    comptime has_qual = False
    """Whether the layout includes quality scores."""
    comptime has_ids = False
    """Whether the layout includes identifiers."""
    var num_records: Int
    """Live row count, excluding unused capacity."""
    var seq_len: Int64
    """Total number of base positions across live rows."""
    var ends: DeviceBuffer[.int64]
    """Exclusive cumulative row ends in base positions."""
    var sequence_buffer: DeviceBuffer[_dtype[Self.encoding]]
    """Contiguous device sequence storage in the selected encoding."""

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
        self.ends = columns.ends.take()
        self.sequence_buffer = columns.sequence.take()

    def __len__(self) -> Int:
        """Count reads, independent of how many bases each contains."""
        return self.num_records

    def view(
        self,
    ) raises -> _SeqArg[
        Self.e, origin_of(self.sequence_buffer), origin_of(self.ends)
    ]:
        """Borrow live columns for a kernel launch on the upload stream."""
        return _SeqArg[Self.e, _, _](
            self.sequence_buffer.device_ptr(),
            self.seq_len,
            self.ends.device_ptr(),
            Int64(self.num_records),
        )

    def copy_columns_to_host(self, ctx: DeviceContext) raises -> Self.Host:
        """Synchronize and return the live column and its row endpoints."""
        return _download[Self](
            ctx, self._buffers(), self.num_records, self.seq_len, 0, False
        )

    @staticmethod
    def _from_host(
        var seq: Optional[HostBuffer[_dtype[Self.encoding]]],
        var qual: Optional[HostBuffer[.uint8]],
        var ends: HostBuffer[.int64],
        bases: Int64,
        offset: Byte,
        solexa: Bool,
    ) -> Self.Host:
        return HostSeq[Self.e](seq.take(), ends^, bases)

    def _buffers(self) -> _Buffers[Self.encoding]:
        var out = _Buffers[Self.encoding]()
        out.ends = self.ends.copy()
        out.sequence = self.sequence_buffer.copy()
        return out^


struct Qual(_Projection):
    """Upload encoded quality bytes and row endpoints without IDs or bases. Use
    the encoding metadata to interpret scores.
    """

    comptime View = QualView
    """Kernel argument type borrowing the selected columns."""
    comptime Host = HostQual
    """Host representation for a download of these columns."""
    comptime encoding = Encoding.raw
    """Compile-time sequence representation for this layout."""
    comptime has_seq = False
    """Whether the layout includes sequence data."""
    comptime has_qual = True
    """Whether the layout includes quality scores."""
    comptime has_ids = False
    """Whether the layout includes identifiers."""
    var num_records: Int
    """Live row count, excluding unused capacity."""
    var seq_len: Int64
    """Total number of base positions across live rows."""
    var quality_offset: Byte
    """ASCII offset for the encoded quality bytes."""
    var is_solexa: Bool
    """Whether the quality column uses Solexa log odds."""
    var ends: DeviceBuffer[.int64]
    """Exclusive cumulative row ends in base positions."""
    var qual_buffer: DeviceBuffer[.uint8]
    """Contiguous encoded quality bytes in device memory."""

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
        self.ends = columns.ends.take()
        self.qual_buffer = columns.quality.take()

    def __len__(self) -> Int:
        """Count reads, independent of how many bases each contains."""
        return self.num_records

    def view(
        self,
    ) raises -> _QualArg[origin_of(self.qual_buffer), origin_of(self.ends)]:
        """Borrow live columns for a kernel launch on the upload stream."""
        return _QualArg[origin_of(self.qual_buffer), origin_of(self.ends)](
            self.qual_buffer.device_ptr(),
            self.seq_len,
            self.ends.device_ptr(),
            Int64(self.num_records),
            self.quality_offset,
            self.is_solexa,
        )

    def copy_columns_to_host(self, ctx: DeviceContext) raises -> Self.Host:
        """Synchronize and return the live column and its row endpoints."""
        return _download[Self](
            ctx,
            self._buffers(),
            self.num_records,
            self.seq_len,
            self.quality_offset,
            self.is_solexa,
        )

    @staticmethod
    def _from_host(
        var seq: Optional[HostBuffer[_dtype[Self.encoding]]],
        var qual: Optional[HostBuffer[.uint8]],
        var ends: HostBuffer[.int64],
        bases: Int64,
        offset: Byte,
        solexa: Bool,
    ) -> Self.Host:
        return HostQual(
            HostSeq[Encoding.raw](qual.take(), ends^, bases), offset, solexa
        )

    def _buffers(self) -> _Buffers[Self.encoding]:
        var out = _Buffers[Self.encoding]()
        out.ends = self.ends.copy()
        out.quality = self.qual_buffer.copy()
        return out^


struct Both[e: Int = Encoding.raw](_Projection):
    """Upload sequences and encoded qualities without IDs. Shared endpoints count
    logical bases even when the sequence is packed.
    """

    comptime View = BothView[Self.e]
    """Kernel argument type borrowing the selected columns."""
    comptime Host = HostBoth[Self.e]
    """Host representation for a download of these columns."""
    comptime encoding = Self.e
    """Compile-time sequence representation for this layout."""
    comptime has_seq = True
    """Whether the layout includes sequence data."""
    comptime has_qual = True
    """Whether the layout includes quality scores."""
    comptime has_ids = False
    """Whether the layout includes identifiers."""
    var num_records: Int
    """Live row count, excluding unused capacity."""
    var seq_len: Int64
    """Total number of base positions across live rows."""
    var quality_offset: Byte
    """ASCII offset for the encoded quality bytes."""
    var is_solexa: Bool
    """Whether the quality column uses Solexa log odds."""
    var ends: DeviceBuffer[.int64]
    """Exclusive cumulative row ends in base positions."""
    var sequence_buffer: DeviceBuffer[_dtype[Self.encoding]]
    """Contiguous device sequence storage in the selected encoding."""
    var qual_buffer: DeviceBuffer[.uint8]
    """Contiguous encoded quality bytes in device memory."""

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
        self.ends = columns.ends.take()
        self.sequence_buffer = columns.sequence.take()
        self.qual_buffer = columns.quality.take()

    def __len__(self) -> Int:
        """Count reads, independent of how many bases each contains."""
        return self.num_records

    def view(
        self,
    ) raises -> _BothArg[
        Self.e,
        origin_of(self.sequence_buffer),
        origin_of(self.ends),
        origin_of(self.qual_buffer),
    ]:
        """Borrow live columns for a kernel launch on the upload stream."""
        return _BothArg[
            Self.e,
            origin_of(self.sequence_buffer),
            origin_of(self.ends),
            origin_of(self.qual_buffer),
        ](
            self.sequence_buffer.device_ptr(),
            self.seq_len,
            self.ends.device_ptr(),
            Int64(self.num_records),
            self.quality_offset,
            self.is_solexa,
            self.qual_buffer.device_ptr(),
        )

    def copy_columns_to_host[
        P: _Projection = Both[Self.e]
    ](self, ctx: DeviceContext) raises -> P.Host:
        """Download Seq, Qual or Both. Match the sequence encoding for projections
        containing bases. Packed bases stay packed.
        """
        return _download[P](
            ctx,
            self._buffers(),
            self.num_records,
            self.seq_len,
            self.quality_offset,
            self.is_solexa,
        )

    @staticmethod
    def _from_host(
        var seq: Optional[HostBuffer[_dtype[Self.encoding]]],
        var qual: Optional[HostBuffer[.uint8]],
        var ends: HostBuffer[.int64],
        bases: Int64,
        offset: Byte,
        solexa: Bool,
    ) -> Self.Host:
        return HostBoth[Self.e](
            HostSeq[Self.e](seq.take(), ends^, bases),
            qual.take(),
            offset,
            solexa,
        )

    def _buffers(self) -> _Buffers[Self.encoding]:
        var out = _Buffers[Self.encoding]()
        out.ends = self.ends.copy()
        out.sequence = self.sequence_buffer.copy()
        out.quality = self.qual_buffer.copy()
        return out^


def _download[
    P: _Projection, e: Int
](
    ctx: DeviceContext,
    var buffers: _Buffers[e],
    rows: Int,
    bases: Int64,
    offset: Byte,
    solexa: Bool,
) raises -> P.Host:
    comptime assert (
        not P.has_seq or P.encoding == e
    ), "Sequence encoding mismatch"
    var ends = ctx.enqueue_create_host_buffer[.int64](rows)
    var seq = Optional[HostBuffer[_dtype[P.encoding]]]()
    var qual = Optional[HostBuffer[.uint8]]()
    comptime if P.has_seq:
        seq = ctx.enqueue_create_host_buffer[_dtype[P.encoding]](
            _elements[e](Int(bases))
        )
    comptime if P.has_qual:
        qual = ctx.enqueue_create_host_buffer[.uint8](Int(bases))
    try:
        _copy_live(ctx, ends, buffers.ends.value())
        comptime if P.has_seq:
            _copy_live(
                ctx,
                seq.value(),
                rebind[DeviceBuffer[_dtype[P.encoding]]](
                    buffers.sequence.value()
                ),
            )
        comptime if P.has_qual:
            _copy_live(ctx, qual.value(), buffers.quality.value())
    finally:
        ctx.synchronize()
    return P._from_host(seq^, qual^, ends^, bases, offset, solexa)


def _copy_live[
    d: DType
](ctx: DeviceContext, dst: HostBuffer[d], src: DeviceBuffer[d]) raises:
    """Copy the live prefix when a reused device allocation has spare capacity.
    """
    if len(dst):
        ctx.enqueue_copy(dst, src.create_sub_buffer[d](0, len(dst)))
