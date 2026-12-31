"""Borrow native, length-prefixed BAM records from contiguous storage."""

from blazeseq.alignment.fields import _le32
from blazeseq.alignment.header import AlignmentHeader
from .decode import _BamBounds, _body_size
from .record import BamView


struct BamBatchView[d: ImmOrigin, o: ImmOrigin](Sized):
    """Borrow a headerless record stream with N + 1 byte offsets.

    The constructor checks every boundary and length prefix. Access checks
    the variable field layout. Call row.validate() for deferred checks.
    """

    var _data: Span[Byte, Self.d]
    var _offsets: Span[Int64, Self.o]

    def __init__(
        out self, data: Span[Byte, Self.d], offsets: Span[Int64, Self.o]
    ) raises:
        """Borrow encoded BAM bytes and row boundaries. Reject invalid
        offsets before exposing the batch.
        """
        if not len(offsets) or offsets[0] != 0:
            raise Error("Expected initial BAM offset zero")
        var begin = 0
        for i in range(1, len(offsets)):
            var end = Int(offsets[i])
            if end < begin + 36 or end > len(data):
                raise Error("Invalid BAM record boundary")
            if _body_size(_le32(data, begin), len(data)) != end - begin - 4:
                raise Error("BAM length disagrees with offsets")
            begin = end
        if begin != len(data):
            raise Error("Trailing BAM record bytes")
        self._data = data
        self._offsets = offsets

    def __len__(self) -> Int:
        """Count alignment records in the batch."""
        return len(self._offsets) - 1

    def encoded_record(self, i: Int) raises -> Span[Byte, Self.d]:
        """Borrow the length word and encoded body together. The length word
        counts only the bytes following it.
        """
        if i < 0 or i >= len(self):
            raise Error("Invalid BAM batch index")
        return self._data[Int(self._offsets[i]) : Int(self._offsets[i + 1])]

    def row(
        self, i: Int, header: AlignmentHeader
    ) raises -> BamView[
        Self.d, origin_of(header._bytes[0], header._locations[0])
    ]:
        """Resolve numeric IDs with the original reference dictionary. A reordered
        dictionary can silently assign different names.
        """
        var body = self.encoded_record(i)[4:]
        var names, locations = header._dictionary()
        return BamView(body, _BamBounds.scan(body), locations, names)
