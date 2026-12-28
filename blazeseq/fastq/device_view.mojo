"""Read-only FASTQ launch arguments and their kernel-side representations."""

from std.builtin.device_passable import DevicePassable, DeviceTypeEncoder
from std.memory import MutOpaquePointer

from max.gpu.host import DevicePointer

from .packed import Encoding, PackedDnaView, _elements

comptime _dtype[e: Int] = DType.uint8 if e == Encoding.raw else DType.uint32


comptime _Read[e: Int, o: ImmOrigin] = Span[
    Byte, o
] if e == Encoding.raw else PackedDnaView[e, o]


# Field order must agree between each launch argument and its device type.
# Encode each pointer through MAX so host handles never become kernel pointers.
trait _LaunchArg(DevicePassable, Movable):
    def _to_device_type(
        self, mut encoder: Some[DeviceTypeEncoder], target: MutOpaquePointer[_]
    ):
        encoder.encode_fields[Self.device_type](self, target)


trait _ColumnView(DevicePassable, Sized, TrivialRegisterPassable):
    comptime encoding: Int

    def _column(self) -> SeqView[Self.encoding]:
        ...

    def __len__(self) -> Int:
        return len(self._column())

    def start(self, i: Int) -> Int:
        return self._column().start(i)

    def end(self, i: Int) -> Int:
        return self._column().end(i)

    def length(self, i: Int) -> Int:
        return self._column().length(i)

    def _to_device_type(
        self, mut encoder: Some[DeviceTypeEncoder], target: MutOpaquePointer[_]
    ):
        encoder.encode_fields(self, target)


@fieldwise_init
struct SeqView[e: Int](DevicePassable, Sized, TrivialRegisterPassable):
    """Index a packed or raw sequence column by logical read number."""

    comptime device_type = Self
    var _data: ImmPointer[Scalar[_dtype[Self.e]], ImmUntrackedOrigin]
    var seq_len: Int64
    var _ends: ImmPointer[Int64, ImmUntrackedOrigin]
    var _count: Int64

    def _to_device_type(
        self, mut encoder: Some[DeviceTypeEncoder], target: MutOpaquePointer[_]
    ):
        encoder.encode_fields(self, target)

    def __len__(self) -> Int:
        return Int(self._count)

    def start(self, i: Int) -> Int:
        assert 0 <= i < len(self)
        return Int(self._ends[unsafe_offset=i - 1]) if i else 0

    def end(self, i: Int) -> Int:
        assert 0 <= i < len(self)
        return Int(self._ends[unsafe_offset=i])

    def length(self, i: Int) -> Int:
        return self.end(i) - self.start(i)

    def __getitem__(self, i: Int) -> _Read[Self.e, ImmUntrackedOrigin]:
        var data = Span(
            unsafe_ptr=self._data, length=_elements[Self.e](Int(self.seq_len))
        )
        var lo = self.start(i)
        comptime if Self.e == Encoding.raw:
            return rebind[_Read[Self.e, ImmUntrackedOrigin]](
                data[lo : self.end(i)]
            )
        else:
            return rebind[_Read[Self.e, ImmUntrackedOrigin]](
                PackedDnaView[Self.e, ImmUntrackedOrigin](
                    rebind[Span[UInt32, ImmUntrackedOrigin]](data),
                    self.end(i) - lo,
                    start=lo,
                )
            )


@fieldwise_init
struct SequenceQualityView[e: Int, a: ImmOrigin, b: ImmOrigin](
    Sized, TrivialRegisterPassable
):
    """Borrow one sequence and its quality bytes."""

    var _seq: _Read[Self.e, Self.a]
    var _qual: Span[Byte, Self.b]

    def __len__(self) -> Int:
        return len(self._qual)

    def sequence(self) -> _Read[Self.e, Self.a]:
        return self._seq

    def quality(self) -> Span[Byte, Self.b]:
        return self._qual


@fieldwise_init
struct FastqRowView[e: Int](Sized, TrivialRegisterPassable):
    """Borrow one complete FASTQ row in a kernel."""

    var _seq: _Read[Self.e, ImmUntrackedOrigin]
    var _qual: Span[Byte, ImmUntrackedOrigin]
    var _id: Span[Byte, ImmUntrackedOrigin]

    def __len__(self) -> Int:
        return len(self._qual)

    def sequence(self) -> _Read[Self.e, ImmUntrackedOrigin]:
        return self._seq

    def quality(self) -> Span[Byte, ImmUntrackedOrigin]:
        return self._qual

    def id(self) -> Span[Byte, ImmUntrackedOrigin]:
        return self._id


@fieldwise_init
struct QualView(_ColumnView):
    """Borrow raw quality bytes, preserving their encoding metadata."""

    comptime encoding = Encoding.raw
    var _data: ImmPointer[Byte, ImmUntrackedOrigin]
    var seq_len: Int64
    var _ends: ImmPointer[Int64, ImmUntrackedOrigin]
    var _count: Int64
    var quality_offset: Byte
    var is_solexa: Bool

    comptime device_type = Self

    def _column(self) -> SeqView[Encoding.raw]:
        return SeqView[Encoding.raw](
            self._data, self.seq_len, self._ends, self._count
        )

    def __getitem__(self, i: Int) -> _Read[Encoding.raw, ImmUntrackedOrigin]:
        return self._column()[i]


@fieldwise_init
struct BothView[e: Int](_ColumnView):
    """Borrow matched sequence and quality slices on the device."""

    comptime encoding = Self.e
    var _data: ImmPointer[Scalar[_dtype[Self.e]], ImmUntrackedOrigin]
    var seq_len: Int64
    var _ends: ImmPointer[Int64, ImmUntrackedOrigin]
    var _count: Int64
    var quality_offset: Byte
    var is_solexa: Bool
    var _quality: ImmPointer[Byte, ImmUntrackedOrigin]

    comptime device_type = Self

    def _column(self) -> SeqView[Self.e]:
        return SeqView[Self.e](
            self._data, self.seq_len, self._ends, self._count
        )

    def __getitem__(
        self, i: Int
    ) -> SequenceQualityView[Self.e, ImmUntrackedOrigin, ImmUntrackedOrigin]:
        var q = Span(unsafe_ptr=self._quality, length=Int(self.seq_len))[
            self.start(i) : self.end(i)
        ]
        return SequenceQualityView[
            Self.e, ImmUntrackedOrigin, ImmUntrackedOrigin
        ](self._column()[i], q)


@fieldwise_init
struct FastqBatchView[e: Int](_ColumnView):
    """Index complete FASTQ rows on the device."""

    comptime encoding = Self.e
    var _data: ImmPointer[Scalar[_dtype[Self.e]], ImmUntrackedOrigin]
    var seq_len: Int64
    var _ends: ImmPointer[Int64, ImmUntrackedOrigin]
    var _count: Int64
    var quality_offset: Byte
    var is_solexa: Bool
    var _quality: ImmPointer[Byte, ImmUntrackedOrigin]
    var _ids: ImmPointer[Byte, ImmUntrackedOrigin]
    var _id_ends: ImmPointer[Int64, ImmUntrackedOrigin]
    var _id_bytes: Int64

    comptime device_type = Self

    def _column(self) -> SeqView[Self.e]:
        return SeqView[Self.e](
            self._data, self.seq_len, self._ends, self._count
        )

    def __getitem__(self, i: Int) -> FastqRowView[Self.e]:
        var q = Span(unsafe_ptr=self._quality, length=Int(self.seq_len))[
            self.start(i) : self.end(i)
        ]
        var names = SeqView[Encoding.raw](
            self._ids, self._id_bytes, self._id_ends, self._count
        )
        return FastqRowView[Self.e](self._column()[i], q, names[i])


@fieldwise_init
struct _SeqArg[e: Int, data_origin: ImmOrigin, ends_origin: ImmOrigin](
    _LaunchArg
):
    comptime device_type = SeqView[Self.e]
    var data: DevicePointer[_dtype[Self.e], Self.data_origin]
    var bases: Int64
    var ends: DevicePointer[.int64, Self.ends_origin]
    var rows: Int64


@fieldwise_init
struct _QualArg[data_origin: ImmOrigin, ends_origin: ImmOrigin](_LaunchArg):
    comptime device_type = QualView
    var data: DevicePointer[.uint8, Self.data_origin]
    var seq_len: Int64
    var ends: DevicePointer[.int64, Self.ends_origin]
    var count: Int64
    var quality_offset: Byte
    var is_solexa: Bool


@fieldwise_init
struct _BothArg[
    e: Int,
    data_origin: ImmOrigin,
    ends_origin: ImmOrigin,
    quality_origin: ImmOrigin,
](_LaunchArg):
    comptime device_type = BothView[Self.e]
    var data: DevicePointer[_dtype[Self.e], Self.data_origin]
    var seq_len: Int64
    var ends: DevicePointer[.int64, Self.ends_origin]
    var count: Int64
    var quality_offset: Byte
    var is_solexa: Bool
    var quality: DevicePointer[.uint8, Self.quality_origin]


@fieldwise_init
struct _FastqArg[
    e: Int,
    data_origin: ImmOrigin,
    ends_origin: ImmOrigin,
    quality_origin: ImmOrigin,
    ids_origin: ImmOrigin,
    id_ends_origin: ImmOrigin,
](_LaunchArg):
    var data: DevicePointer[_dtype[Self.e], Self.data_origin]
    var seq_len: Int64
    var ends: DevicePointer[.int64, Self.ends_origin]
    var count: Int64
    var quality_offset: Byte
    var is_solexa: Bool
    var quality: DevicePointer[.uint8, Self.quality_origin]
    var ids: DevicePointer[.uint8, Self.ids_origin]
    var id_ends: DevicePointer[.int64, Self.id_ends_origin]
    var id_bytes: Int64
    comptime device_type = FastqBatchView[Self.e]
