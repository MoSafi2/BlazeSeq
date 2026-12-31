"""Retainable SAM text and row-relative parsed field ranges."""

from blazeseq.alignment.record import _Layout
from blazeseq.alignment.decoded import DecodedAlignmentBatch
from .record import SamView


struct SamBatch(Movable, Sized):
    """Retain native SAM lines with one LF per line and N + 1 byte offsets.

    Keep the batch to retain its borrowed rows across further batch reads. Copy
    one row with `to_record()` to release the rest. Use `decoded_batches()` to
    unpack and validate all fields including auxiliary data.
    """

    var _data: List[Byte]
    var _offsets: List[Int64]
    var _layouts: List[_Layout]

    def __init__(out self):
        """Create an empty batch ready to receive alignment records."""
        self._data = List[Byte]()
        self._offsets = [Int64(0)]
        self._layouts = List[_Layout]()

    def __len__(self) -> Int:
        """Count alignment records in the batch."""
        return len(self._layouts)

    def __getitem__(self, i: Int) raises -> type_of(self._at(0)):
        """Borrow a zero-based row. An index outside the batch raises an
        error.
        """
        if i < 0 or i >= len(self):
            raise Error("Invalid SAM batch index")
        return self._at(i)

    def __iter__(ref[_] self) -> _Rows[origin_of(self)]:
        """Iterate over borrowed rows in input order."""
        return _Rows(Pointer(to=self), 0)

    def clear(mut self):
        """Discard rows and retain the text and layout allocations."""
        self._data.clear()
        self._offsets.clear()
        self._offsets.append(0)
        self._layouts.clear()

    def decode(self) raises -> DecodedAlignmentBatch:
        """Validate and materialize independent logical fields."""
        var result = DecodedAlignmentBatch()
        self.decode_into(result)
        return result^

    def decode_into(self, mut dst: DecodedAlignmentBatch) raises:
        """Decode into a reusable pool. After an error it contains only the
        successfully decoded prefix of this batch.
        """
        dst.clear()
        for row in self:
            dst._decode(row)

    def encoded_size(self) -> Int:
        """Return the size of the encoded SAM data in bytes."""
        return len(self._data)

    def copy_encoded_into[
        d: MutOrigin, o: MutOrigin
    ](self, data: Span[Byte, d], offsets: Span[Int64, o]) raises:
        """Copy LF-terminated lines and boundaries after checking both capacities.
        """
        if len(data) < len(self._data) or len(offsets) < len(self._offsets):
            raise Error("Insufficient SAM batch capacity")
        data[: len(self._data)].copy_from(Span(self._data))
        offsets[: len(self._offsets)].copy_from(Span(self._offsets))

    def _append[o: ImmOrigin](mut self, row: SamView[o]):
        self._data.extend(row._data)
        self._data.append(10)
        self._offsets.append(Int64(len(self._data)))
        self._layouts.append(row._layout)

    def _at(self, i: Int) -> SamView[origin_of(self._data[0])]:
        return SamView(
            Span(self._data)[
                Int(self._offsets[i]) : Int(self._offsets[i + 1]) - 1
            ],
            self._layouts[i],
        )


@fieldwise_init
struct _Rows[o: ImmOrigin](Movable):
    var batch: Pointer[SamBatch, Self.o]
    var i: Int

    def __next__(mut self) raises StopIteration -> type_of(self.batch[]._at(0)):
        """Return the next borrowed row or raise StopIteration at the end."""
        if self.i == len(self.batch[]):
            raise StopIteration()
        self.i += 1
        return self.batch[]._at(self.i - 1)
