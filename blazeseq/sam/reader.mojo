"""Sequential SAM input and indexed reads over BGZF."""

from blazeseq.CONSTS import DEFAULT_CAPACITY, MAX_CAPACITY
from blazeseq.alignment.decoded import DecodedAlignment
from blazeseq.alignment.reader import _AlignmentReader, _IndexSource
from blazeseq.alignment.cursor import _QuerySource, _Query
from blazeseq.alignment.query import _PlanStorage, AlignmentQueryPlan
from blazeseq.alignment import AlignmentHeader, AlignmentRecord, AlignmentView
from blazeseq.errors import ParseError, _report_diagnostic
from std.pathlib import Path
from blazeseq.io import (
    Reader,
    FileReader,
    GzipReader,
    LineIterator,
    Tellable,
    Seekable,
    BgzfBackend,
    BgzfReader,
    VirtualOffset,
)
from blazeseq.io.bgzf import _positioned, _indexed
from blazeseq.sam.scan import scan, add_header_line


struct SamReader[R: Reader = GzipReader[FileReader]](
    Seekable where _indexed[R],
    Tellable where _positioned[R],
    _AlignmentReader,
    _IndexSource where _positioned[R],
    _QuerySource where _indexed[R],
):
    """Read SAM with checked mandatory fields and deferred auxiliary values.

    Pass strict=True to any constructor to check all tags during encoded
    reads. Decoded reads always validate the complete record.
    """

    comptime Position = VirtualOffset
    comptime _Row[o: MutOrigin] = AlignmentView[
        type_of(Span[Self, o]()[0]._lines.buffer.view()).origin
    ]

    var _first: VirtualOffset
    var _lines: LineIterator[Self.R]
    var _header: AlignmentHeader
    var _require_dictionary: Bool
    var _number: Int
    var _failed: Bool
    var _strict: Bool

    def __init__(
        out self,
        var reader: Self.R,
        *,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
        max_header_bytes: Int = MAX_CAPACITY,
        strict: Bool = False,
        require_dictionary: Bool = False,
    ) raises:
        """Read plain SAM from a byte source. Require named references to resolve with require_dictionary=True.
        """
        if capacity <= 0 or max_capacity < capacity or max_header_bytes < 0:
            raise Error("Invalid SAM capacity")
        self._lines = LineIterator(reader^, capacity, True, max_capacity)
        self._header = AlignmentHeader()
        self._failed = False
        self._strict = strict
        self._number = 0
        self._first = VirtualOffset(0)
        self._require_dictionary = require_dictionary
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
            self._first = self.tell()

    def __init__(
        out self: SamReader[GzipReader[FileReader]],
        path: String,
        *,
        threads: Int = 1,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
        max_header_bytes: Int = MAX_CAPACITY,
        strict: Bool = False,
        require_dictionary: Bool = False,
    ) raises:
        """Open plain or gzip SAM by path. Named references must match a supplied dictionary.
        """
        self = type_of(self)(
            GzipReader[FileReader](path, threads=threads),
            capacity=capacity,
            max_capacity=max_capacity,
            max_header_bytes=max_header_bytes,
            strict=strict,
            require_dictionary=require_dictionary,
        )

    @staticmethod
    def open_bgzf(
        path: String,
        *,
        backend: BgzfBackend = .auto,
        workers: Int = 1,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
        max_header_bytes: Int = MAX_CAPACITY,
        strict: Bool = False,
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
            strict=strict,
            require_dictionary=require_dictionary,
        )

    def _first_offset(self) -> VirtualOffset:
        return self._first

    def tell(self) -> VirtualOffset where _positioned[Self.R]:
        """Return the next SAM record boundary, including buffered lookahead."""
        ref buffer = self._lines.buffer
        return buffer.source._tell(len(buffer))

    def seek(
        mut self, position: VirtualOffset
    ) raises where (
        _indexed[Self.R]
    ) else "SAM seek requires seekable BGZF input":
        """Resume at a saved boundary. Line and record counts restart here."""
        if position.packed < self._first.packed:
            raise Error("Cannot seek into the SAM header")
        self._failed = True
        self._lines._after_seek()
        self._lines.buffer.source.seek(rebind[Self.R.Position](position))
        self._number = 0
        self._failed = False

    def has_more(self) -> Bool:
        """Check for possible input. Use next_view() to confirm clean EOF."""
        return not self._failed and self._lines.has_more()

    def header(ref[_] self) -> ref[self] AlignmentHeader:
        """Borrow the header and ordered reference dictionary."""
        return self._header

    def next_view[
        o: MutOrigin
    ](ref[o] self,) raises ParseError -> Optional[Self._Row[o]]:
        """Borrow one row. Tag validation can be deferred unless strict=True."""
        return self._next_view(False)

    def _next_view[
        o: MutOrigin
    ](ref[o] self, strict: Bool) raises ParseError -> Optional[Self._Row[o]]:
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
                var layout = scan(
                    line,
                    self._header,
                    self._require_dictionary,
                    strict or self._strict,
                )
                self._number += 1
                self._failed = False
                return AlignmentView(line, layout, line)
        except e:
            raise ParseError(String(e), self._number + 1, number, pos)
        self._failed = False
        return None

    def read_into(
        mut self, mut record: DecodedAlignment
    ) raises ParseError -> Bool:
        """Replace the decoded owner on success. Preserve it on EOF or error."""
        guard case .some(row) = self._next_view(True) else:
            return False
        row._store_checked(record)
        return True

    def read_into(
        mut self, mut record: AlignmentRecord
    ) raises ParseError -> Bool:
        """Preserve the previous record on EOF or error."""
        guard case .some(row) = self.next_view() else:
            return False
        record.replace(row)
        return True

    def views(mut self) -> _Views[Self.R, origin_of(self)]:
        """Iterate borrowed alignments. Report a parse error and stop."""
        return _Views(Pointer(to=self))


@fieldwise_init
struct _Views[R: Reader, o: MutOrigin](Movable):
    var src: Pointer[SamReader[Self.R], Self.o]

    def __iter__(var self) -> Self:
        return self^

    def __next__(
        mut self,
    ) raises StopIteration -> AlignmentView[
        type_of(self.src[]._lines.buffer.view()).origin
    ]:
        try:
            if case .some(row) = self.src[].next_view():
                return row
        except err:
            _report_diagnostic(err)
        raise StopIteration()

    def enumerate(var self, start: Int = 0) -> _Enumerate[Self.R, Self.o]:
        return _Enumerate(self^, start)


@fieldwise_init
struct _Enumerate[R: Reader, o: MutOrigin](Movable):
    var cursor: _Views[Self.R, Self.o]
    var index: Int

    def __iter__(var self) -> Self:
        return self^

    def __next__(
        mut self,
    ) raises StopIteration -> Tuple[Int, type_of(self.cursor.__next__())]:
        var i = self.index
        self.index += 1
        return i, self.cursor.__next__()


comptime SamQuery[
    R: Reader, o: MutOrigin, P: _PlanStorage = AlignmentQueryPlan
] where _indexed[R] = _Query[SamReader[R], o, P]
