"""Typed FASTQ projections. Only selected device columns survive handoff."""

from max.gpu.host import DeviceBuffer, DeviceContext, HostBuffer
from blazeseq.fastq.packed import Encoding, PackedDnaView, _elements
from blazeseq.fastq.record_batch import FastqBatch
from blazeseq.fastq.record import FastqRecord


comptime _dtype[e: Int] = DType.uint8 if e == Encoding.raw else DType.uint32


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


trait _Layout(Deinitable, Movable):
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


struct Seq[e: Int = Encoding.raw](_Layout):
    """Sequences and logical base endpoints."""

    comptime encoding = Self.e
    comptime has_seq = True
    comptime has_qual = False
    comptime has_ids = False
    var num_records: Int
    var seq_len: Int64
    var ends: DeviceBuffer[.int64]
    var sequence_buffer: DeviceBuffer[_dtype[Self.encoding]]

    def __init__(
        out self,
        var columns: _Buffers[Self.encoding],
        rows: Int,
        bases: Int,
        ids: Int,
        offset: Byte,
        is_solexa: Bool,
    ):
        self.num_records = rows
        self.seq_len = Int64(bases)
        self.ends = columns.ends.take()
        self.sequence_buffer = columns.sequence.take()

    def _buffers(self) -> _Buffers[Self.encoding]:
        var out = _Buffers[Self.encoding]()
        out.ends = self.ends.copy()
        out.sequence = self.sequence_buffer.copy()
        return out^


struct Qual(_Layout):
    """Raw qualities and logical base endpoints."""

    comptime encoding = Encoding.raw
    comptime has_seq = False
    comptime has_qual = True
    comptime has_ids = False
    var num_records: Int
    var seq_len: Int64
    var quality_offset: Byte
    var is_solexa: Bool
    var ends: DeviceBuffer[.int64]
    var qual_buffer: DeviceBuffer[.uint8]

    def __init__(
        out self,
        var columns: _Buffers[Self.encoding],
        rows: Int,
        bases: Int,
        ids: Int,
        offset: Byte,
        is_solexa: Bool,
    ):
        self.num_records = rows
        self.seq_len = Int64(bases)
        self.quality_offset = offset
        self.is_solexa = is_solexa
        self.ends = columns.ends.take()
        self.qual_buffer = columns.quality.take()

    def _buffers(self) -> _Buffers[Self.encoding]:
        var out = _Buffers[Self.encoding]()
        out.ends = self.ends.copy()
        out.quality = self.qual_buffer.copy()
        return out^


struct Both[e: Int = Encoding.raw](_Layout):
    """Sequences and qualities with shared logical endpoints."""

    comptime encoding = Self.e
    comptime has_seq = True
    comptime has_qual = True
    comptime has_ids = False
    var num_records: Int
    var seq_len: Int64
    var quality_offset: Byte
    var is_solexa: Bool
    var ends: DeviceBuffer[.int64]
    var sequence_buffer: DeviceBuffer[_dtype[Self.encoding]]
    var qual_buffer: DeviceBuffer[.uint8]

    def __init__(
        out self,
        var columns: _Buffers[Self.encoding],
        rows: Int,
        bases: Int,
        ids: Int,
        offset: Byte,
        is_solexa: Bool,
    ):
        self.num_records = rows
        self.seq_len = Int64(bases)
        self.quality_offset = offset
        self.is_solexa = is_solexa
        self.ends = columns.ends.take()
        self.sequence_buffer = columns.sequence.take()
        self.qual_buffer = columns.quality.take()

    def _buffers(self) -> _Buffers[Self.encoding]:
        var out = _Buffers[Self.encoding]()
        out.ends = self.ends.copy()
        out.sequence = self.sequence_buffer.copy()
        out.quality = self.qual_buffer.copy()
        return out^


struct Full[e: Int = Encoding.raw](_Layout):
    """All FASTQ fields, with optional packed sequence storage."""

    comptime encoding = Self.e
    comptime has_seq = True
    comptime has_qual = True
    comptime has_ids = True
    var num_records: Int
    var seq_len: Int64
    var quality_offset: Byte
    var is_solexa: Bool
    var total_id_bytes: Int64
    var ends: DeviceBuffer[.int64]
    var sequence_buffer: DeviceBuffer[_dtype[Self.encoding]]
    var qual_buffer: DeviceBuffer[.uint8]
    var id_buffer: DeviceBuffer[.uint8]
    var id_ends: DeviceBuffer[.int64]

    def __init__(
        out self,
        var columns: _Buffers[Self.encoding],
        rows: Int,
        bases: Int,
        ids: Int,
        offset: Byte,
        is_solexa: Bool,
    ):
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

    def _buffers(self) -> _Buffers[Self.encoding]:
        var out = _Buffers[Self.encoding]()
        out.ends = self.ends.copy()
        out.sequence = self.sequence_buffer.copy()
        out.quality = self.qual_buffer.copy()
        out.ids = self.id_buffer.copy()
        out.id_ends = self.id_ends.copy()
        return out^

    def copy_to_host(self, ctx: DeviceContext) raises -> FastqBatch:
        """Synchronize and reconstruct only the live records, decoding packed bases.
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
            ctx.enqueue_copy(seq, self.sequence_buffer)
            ctx.enqueue_copy(qual, self.qual_buffer)
            ctx.enqueue_copy(names, self.id_buffer)
            ctx.enqueue_copy(ends, self.ends)
            ctx.enqueue_copy(id_ends, self.id_ends)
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
        return self.copy_to_host(ctx).to_records()
