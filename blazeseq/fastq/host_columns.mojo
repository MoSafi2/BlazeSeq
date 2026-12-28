"""Owned, selectively downloaded FASTQ columns. Packed DNA stays packed."""

from max.gpu.host import HostBuffer

from .device_view import SequenceQualityView, _Read, _dtype
from .packed import Encoding, PackedDnaView


@fieldwise_init
struct HostSeq[e: Int](Movable, Sized):
    """Live sequence data and row ends in pinned host memory."""

    var data: HostBuffer[_dtype[Self.e]]
    var ends: HostBuffer[.int64]
    var seq_len: Int64

    def __len__(self) -> Int:
        return len(self.ends)

    def __getitem__(
        self, i: Int
    ) raises -> _Read[Self.e, type_of(self.data.as_span()).origin]:
        if i < 0 or i >= len(self):
            raise Error("FASTQ column index out of range")
        comptime o = type_of(self.data.as_span()).origin
        var lo = Int(self.ends[i - 1]) if i else 0
        var hi = Int(self.ends[i])
        var data = self.data.as_span()
        comptime if Self.e == Encoding.raw:
            return rebind[_Read[Self.e, o]](data[lo:hi])
        else:
            return rebind[_Read[Self.e, o]](
                PackedDnaView[Self.e, o](
                    rebind[Span[UInt32, o]](data), hi - lo, start=lo
                )
            )


@fieldwise_init
struct HostQual(Movable, Sized):
    """Raw quality bytes and the metadata needed to interpret them."""

    var column: HostSeq[Encoding.raw]
    var quality_offset: Byte
    var is_solexa: Bool

    def __len__(self) -> Int:
        return len(self.column)

    def __getitem__(
        self, i: Int
    ) raises -> Span[Byte, type_of(self.column.data.as_span()).origin]:
        return self.column[i]


@fieldwise_init
struct HostBoth[e: Int](Movable, Sized):
    """Sequences and qualities sharing one set of row ends."""

    var sequences: HostSeq[Self.e]
    var qualities: HostBuffer[.uint8]
    var quality_offset: Byte
    var is_solexa: Bool

    def __len__(self) -> Int:
        return len(self.sequences)

    def __getitem__(
        self, i: Int
    ) raises -> SequenceQualityView[
        Self.e,
        type_of(self.sequences.data.as_span()).origin,
        type_of(self.qualities.as_span()).origin,
    ]:
        if i < 0 or i >= len(self):
            raise Error("FASTQ column index out of range")
        var lo = Int(self.sequences.ends[i - 1]) if i else 0
        var hi = Int(self.sequences.ends[i])
        return SequenceQualityView[
            Self.e,
            type_of(self.sequences.data.as_span()).origin,
            type_of(self.qualities.as_span()).origin,
        ](self.sequences[i], self.qualities.as_span()[lo:hi])
