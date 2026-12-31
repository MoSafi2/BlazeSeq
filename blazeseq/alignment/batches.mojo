"""Bounded batches over sequential SAM and indexed alignment cursors."""

from std.memory import ArcPointer
from blazeseq.errors import ParseError, _report_diagnostic
from blazeseq.bam.batch import (
    BamBatch,
    _Window,
    _WindowCache,
)
from blazeseq.sam.batch import SamBatch
from .reader import _AlignmentReader, _ReaderRow
from .record import _Layout
from .decoded import DecodedAlignmentBatch, _DecodedPool
from .fields import SAM, BAM
from .header import AlignmentHeader


struct _RowBatches[R: _AlignmentReader, decoded: Bool](Movable):
    comptime Element = DecodedAlignmentBatch if Self.decoded else (
        SamBatch if Self.R.encoding == SAM else BamBatch
    )
    var _src: Self.R
    var _header: ArcPointer[AlignmentHeader]
    var _limit: Int
    var _cache: Optional[ArcPointer[_WindowCache]]
    var _error: Optional[ParseError]
    var _done: Bool

    def __init__(
        out self, var src: Self.R, var header: AlignmentHeader, limit: Int
    ) raises:
        if limit < 1:
            raise Error("max_records must be positive")
        self._src = src^
        self._header = ArcPointer(header^)
        self._limit = limit
        self._cache = None
        comptime if not Self.decoded and Self.R.encoding == BAM:
            self._cache = ArcPointer(_WindowCache())
        self._error = None
        self._done = False

    def header(ref[_] self) -> ref[self] AlignmentHeader:
        """Borrow the alignment header for interpreting reference IDs."""
        return self._header[]

    def __iter__(
        mut self,
    ) -> _RowBatchIter[Self.R, Self.decoded, origin_of(self)]:
        """Iterate from the current cursor position."""
        return _RowBatchIter(Pointer(to=self))

    def __iter__(var self) -> Self:
        """Iterate from the current cursor position."""
        return self^

    def __next__(mut self) raises StopIteration -> Self.Element:
        """Yield a batch or stop at EOF. Iteration reports errors and stops. Call
        `next_batch()` to handle errors yourself.
        """
        try:
            if case .some(var batch) = self.next_batch():
                return batch^
        except err:
            _report_diagnostic(err)
        raise StopIteration()

    def read_into(
        mut self, mut dst: SamBatch
    ) raises ParseError -> Bool where Self.Element == SamBatch:
        """Reuse SAM storage. EOF or an error before the first row preserves dst.
        """
        if self._error:
            raise self._error.take()
        if self._done:
            return False
        return self._fill(rebind[Self.Element](dst))

    def next_batch(mut self) raises ParseError -> Optional[Self.Element]:
        """Return the next batch or None at clean EOF. If a later row fails,
        process the valid prefix and call again to receive the error.
        """
        if self._error:
            raise self._error.take()
        if self._done:
            return None
        var result: Self.Element
        comptime if Self.decoded:
            result = DecodedAlignmentBatch()
            result._groups.append(_DecodedPool())
        elif Self.R.encoding == SAM:
            result = SamBatch()
        else:
            var window = _Window(
                self._header.copy(), self._cache.value().copy()
            )
            # The sequential BAM cache reuses the allocation and its length.
            # A query appends packed hits starting at byte zero.
            window.storage.data.clear()
            result = BamBatch(ArcPointer(window^), 0, 0)
        if not self._fill(result):
            return None
        return result^

    def _fill(mut self, mut result: Self.Element) raises ParseError -> Bool:
        var used = 0
        try:
            for _ in range(self._limit):
                comptime if Self.decoded:
                    var layout = Optional[_Layout]()
                    guard case .some(row) = self._src._next_view[True](
                        layout
                    ) else:
                        self._done = True
                        break
                    used += row._append_decoded(
                        result._groups[0], layout.value()
                    )
                else:
                    guard case .some(row) = self._src.next_view() else:
                        self._done = True
                        break
                    comptime if Self.R.encoding == SAM:
                        if not used:
                            result.clear()
                    used += _append(row, result)
                # Soft input-byte budget. Never split the last record.
                if used >= 8 * 1024 * 1024:
                    break
        except err:
            self._done = True
            if not used:
                raise err^
            self._error = err^
        return used != 0


def _append[
    R: _ReaderRow, T: Movable
](row: R, mut dst: T) raises ParseError -> Int:
    comptime assert R._Native == T
    return row._append_encoded(rebind[R._Native](dst))


@fieldwise_init
struct _RowBatchIter[R: _AlignmentReader, decoded: Bool, o: MutOrigin](Movable):
    var stream: Pointer[_RowBatches[Self.R, Self.decoded], Self.o]

    def __next__(
        mut self,
    ) raises StopIteration -> _RowBatches[Self.R, Self.decoded].Element:
        """Yield a batch or stop at EOF. Iteration reports errors and stops. Call
        `next_batch()` to handle errors yourself.
        """
        return self.stream[].__next__()
