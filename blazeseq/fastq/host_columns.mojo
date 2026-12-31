"""Owned, selectively downloaded FASTQ columns. Packed DNA stays packed."""

from max.gpu.host import HostBuffer

from .device_view import SequenceQualityView, _Read, _dtype
from .packed import Encoding, PackedDnaView


@fieldwise_init
struct HostSeq[e: Int](Movable, Sized):
    """Own downloaded sequence data and row ends in pinned memory. Packed
    downloads retain their encoding.
    """

    var data: HostBuffer[_dtype[Self.e]]
    """Sequence storage in the selected encoding, shared by all rows."""
    var ends: HostBuffer[.int64]
    """Exclusive cumulative row ends in base positions."""
    var seq_len: Int64
    """Total number of base positions across live rows."""

    def __len__(self) -> Int:
        """Count reads, independent of how many bases each contains."""
        return len(self.ends)

    def __getitem__(
        self, i: Int
    ) raises -> _Read[Self.e, type_of(self.data.as_span()).origin]:
        """Borrow the sequence data for host row i. An out-of-range index
        raises an error.
        """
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
    """Own downloaded encoded qualities. Use the stored offset and scoring
    convention when converting to numeric scores.
    """

    var column: HostSeq[Encoding.raw]
    """Contiguous quality data and its row boundaries."""
    var quality_offset: Byte
    """ASCII offset for the encoded quality bytes."""
    var is_solexa: Bool
    """Whether the quality column uses Solexa log odds."""

    def __len__(self) -> Int:
        """Count reads, independent of how many bases each contains."""
        return len(self.column)

    def __getitem__(
        self, i: Int
    ) raises -> Span[Byte, type_of(self.column.data.as_span()).origin]:
        """Borrow the encoded quality data for host row i. An out-of-range
        index raises an error.
        """
        return self.column[i]


@fieldwise_init
struct HostBoth[e: Int](Movable, Sized):
    """Own sequences and encoded qualities with shared logical row ends. Use a
    full download if identifiers are required.
    """

    var sequences: HostSeq[Self.e]
    """Downloaded sequence column in the requested encoding."""
    var qualities: HostBuffer[.uint8]
    """Downloaded encoded quality column."""
    var quality_offset: Byte
    """ASCII offset for the encoded quality bytes."""
    var is_solexa: Bool
    """Whether the quality column uses Solexa log odds."""

    def __len__(self) -> Int:
        """Count reads, independent of how many bases each contains."""
        return len(self.sequences)

    def __getitem__(
        self, i: Int
    ) raises -> SequenceQualityView[
        Self.e,
        type_of(self.sequences.data.as_span()).origin,
        type_of(self.qualities.as_span()).origin,
    ]:
        """Borrow the sequence and quality data for host row i. An out-of-
        range index raises an error.
        """
        if i < 0 or i >= len(self):
            raise Error("FASTQ column index out of range")
        var lo = Int(self.sequences.ends[i - 1]) if i else 0
        var hi = Int(self.sequences.ends[i])
        return SequenceQualityView[
            Self.e,
            type_of(self.sequences.data.as_span()).origin,
            type_of(self.qualities.as_span()).origin,
        ](self.sequences[i], self.qualities.as_span()[lo:hi])
