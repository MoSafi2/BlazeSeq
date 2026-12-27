"""Sequential SAM input and indexed reads over BGZF."""

from std.builtin.rebind import downcast
from std.pathlib import Path

from blazeseq.CONSTS import DEFAULT_CAPACITY, MAX_CAPACITY
from blazeseq.alignment import AlignmentHeader
from blazeseq.alignment.cursor import _Query, _QuerySource
from blazeseq.alignment.fields import SAM
from blazeseq.alignment.query import AlignmentQueryPlan, _PlanStorage
from blazeseq.alignment.reader import _AlignmentReader, _Checked, _IndexSource
from blazeseq.errors import ParseError
from blazeseq.io import (
    BgzfBackend,
    BgzfReader,
    BufferedReader,
    FileReader,
    GzipReader,
    LineIterator,
    Reader,
    Seekable,
    Tellable,
    VirtualOffset,
)
from blazeseq.io.bgzf import _BgzfSource, _indexed, _positioned

from blazeseq.alignment.batches import _RowBatches
from .record import SamRecord, SamView
from .scan import add_header_line, scan

comptime SamQuery[
    R: Reader, o: MutOrigin, P: _PlanStorage = AlignmentQueryPlan
] where _indexed[R] = _Query[SamReader[R], o, P]


struct SamReader[R: Reader = GzipReader[FileReader]](
    Seekable where _indexed[R],
    Tellable where _positioned[R],
    _AlignmentReader,
    _IndexSource where _positioned[R],
    _QuerySource where _indexed[R],
):
    """Read SAM with checked mandatory fields and deferred auxiliary values.

    Decoded reads always validate the complete record.
    """

    # Compile-time members
    comptime encoding = SAM
    comptime Record = SamRecord
    comptime Position = VirtualOffset
    comptime _Source = downcast[Self.R, _BgzfSource]
    comptime _Row[o: MutOrigin] = SamView[
        type_of(Span[Self, o]()[0]._lines.buffer.view()).origin
    ]

    # Fields
    var _first: VirtualOffset
    var _header_end: VirtualOffset
    var _lines: LineIterator[Self.R]
    var _header: AlignmentHeader
    var _require_dictionary: Bool
    var _number: Int
    var _failed: Bool

    # Lifecycle methods
    def __init__(
        out self,
        var reader: Self.R,
        *,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
        max_header_bytes: Int = MAX_CAPACITY,
        require_dictionary: Bool = False,
    ) raises:
        """Read plain SAM from a byte source. Require named references to resolve with require_dictionary=True.
        """
        if capacity <= 0 or max_capacity < capacity or max_header_bytes < 0:
            raise Error("Invalid SAM capacity")
        self._lines = LineIterator(reader^, capacity, True, max_capacity)
        self._header = AlignmentHeader()
        self._failed = False
        self._number = 0
        self._first = VirtualOffset(0)
        self._header_end = VirtualOffset(0)
        self._require_dictionary = require_dictionary
        comptime if _positioned[Self.R]:
            self._header_end = self.tell()
        # Probe one byte before consuming a line, including after a refill.
        while True:
            if not len(self._lines.buffer) and not self._lines.buffer.is_eof():
                _ = self._lines.buffer.compact_and_fill()
            if not len(self._lines.buffer) or self._lines.buffer[0] != 64:
                break
            var line = self._lines._read_line[True]().value()
            if self._lines.stream_position() > max_header_bytes:
                raise Error("SAM header exceeds byte limit")
            var start = self._header._text_end
            self._header._bytes.extend(line)
            self._header._text_end += len(line)
            var end = len(line)
            if line[end - 1] == 10:
                end -= 1
            if end and line[end - 1] == 13:
                end -= 1
            add_header_line(self._header, line[:end], start)
            comptime if _positioned[Self.R]:
                ref buffer = self._lines.buffer
                self._header_end = buffer.source._after_header(len(buffer))
        comptime if _positioned[Self.R]:
            self._first = self.tell()

    def __init__(
        out self: SamReader[GzipReader[FileReader]],
        path: String,
        *,
        threads: Int = 1,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
        max_header_bytes: Int = MAX_CAPACITY,
        require_dictionary: Bool = False,
    ) raises:
        """Open plain or gzip SAM by path. Named references must match a supplied dictionary.
        """
        self = type_of(self)(
            GzipReader[FileReader](path, threads=threads),
            capacity=capacity,
            max_capacity=max_capacity,
            max_header_bytes=max_header_bytes,
            require_dictionary=require_dictionary,
        )

    # Factory methods
    @staticmethod
    def open_bgzf(
        path: String,
        *,
        backend: BgzfBackend = .auto,
        workers: Int = 1,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
        max_header_bytes: Int = MAX_CAPACITY,
        require_dictionary: Bool = False,
    ) raises -> SamReader[BgzfReader[FileReader]]:
        """Open BGZF SAM with virtual offsets and explicit decoder settings."""
        return SamReader(
            BgzfReader(
                FileReader(Path(path)), backend=backend, workers=workers
            ),
            capacity=capacity,
            max_capacity=max_capacity,
            max_header_bytes=max_header_bytes,
            require_dictionary=require_dictionary,
        )

    # Trait implementations
    def _first_offset(self) -> VirtualOffset:
        return self._first

    def tell(self) -> VirtualOffset where _positioned[Self.R]:
        """Return the next SAM record boundary, including buffered lookahead."""
        ref buffer = self._lines.buffer
        return buffer.source._tell(len(buffer))

    def _input(
        ref self,
    ) -> ref[self] BufferedReader[Self._Source] where _indexed[Self.R]:
        return self._lines.buffer

    def seek(
        mut self, position: VirtualOffset
    ) raises where (
        _indexed[Self.R]
    ) else "SAM seek requires seekable BGZF input":
        """Resume at a saved boundary. Line and record counts restart here."""
        if (
            position.packed < self._first.packed
            and position != self._header_end
        ):
            raise Error("Cannot seek into the SAM header")
        self._failed = True
        self._lines._after_seek()
        self._lines.buffer.source.seek(rebind[Self.R.Position](position))
        self._number = 0
        self._failed = False

    def header(ref[_] self) -> ref[self] AlignmentHeader:
        """Borrow the header and ordered reference dictionary."""
        return self._header

    def _next_view[
        decoded: Bool, o: MutOrigin
    ](
        ref[o] self, mut checked: _Checked[decoded]
    ) raises ParseError -> Optional[Self._Row[o]]:
        var pos = Int64(self._lines.stream_position())
        var number = self._lines.get_line_number() + 1
        if self._failed:
            raise ParseError(
                "SAM reader stopped after an earlier failure",
                self._number + 1,
                number,
                pos,
            )
        self._failed = True
        try:
            if case .some(line) = self._lines.read_line():
                var layout = scan[decoded](
                    line, self._header, self._require_dictionary
                )
                comptime if decoded:
                    checked = layout
                self._number += 1
                self._failed = False
                return Self._Row[o](line, layout)
        except e:
            raise ParseError(String(e), self._number + 1, number, pos)
        self._failed = False
        return None

    # Public methods
    def has_more(self) -> Bool:
        """Check for possible input. Use next_view() to confirm clean EOF."""
        return not self._failed and self._lines.has_more()

    def batches(
        var self, *, max_records: Int = 4096
    ) raises -> _RowBatches[Self, False]:
        """Consume the remaining rows in order as native batches."""
        var h = self.header().copy()
        return _RowBatches[Self, False](self^, h^, max_records)

    def decoded_batches(
        var self, *, max_records: Int = 4096
    ) raises -> _RowBatches[Self, True]:
        """Consume the remaining rows in order as decoded batches."""
        var h = self.header().copy()
        return _RowBatches[Self, True](self^, h^, max_records)

    def backend(self) -> BgzfBackend where conforms_to(Self.R, _BgzfSource):
        return self._lines.buffer.source.backend()

    def workers(self) -> Int where conforms_to(Self.R, _BgzfSource):
        return self._lines.buffer.source.workers()

    def missing_eof_marker(self) -> Bool where conforms_to(Self.R, _BgzfSource):
        return (
            not self._failed and self._lines.buffer.source.missing_eof_marker()
        )
