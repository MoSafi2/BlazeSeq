"""Sequential SAM input over files, gzip paths and injected byte readers."""

from blazeseq.CONSTS import DEFAULT_CAPACITY, MAX_CAPACITY
from blazeseq.alignment.decoded import DecodedAlignment, _DecodedReader
from blazeseq.alignment import AlignmentHeader, AlignmentRecord, AlignmentView
from blazeseq.errors import ParseError, _report_diagnostic
from blazeseq.io import Reader, FileReader, GzipReader, LineIterator
from blazeseq.sam.scan import scan, add_header_line


struct SamReader[R: Reader = GzipReader[FileReader]](_DecodedReader):
    """Use checked next_view() or next_record() for error-sensitive reads."""

    var _lines: LineIterator[Self.R]
    var _header: AlignmentHeader
    var _require_dictionary: Bool
    var _number: Int
    var _failed: Bool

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
        self._require_dictionary = require_dictionary
        # Probe one byte before consuming a line, including after a refill.
        while True:
            if not len(self._lines.buffer) and not self._lines.buffer.is_eof():
                _ = self._lines.buffer.compact_and_fill()
            if not len(self._lines.buffer) or self._lines.buffer[0] != 64:
                break
            var line = self._lines.next_line()
            if self._lines.stream_position() > max_header_bytes:
                raise Error("SAM header exceeds byte limit")
            add_header_line(self._header, line)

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

    def has_more(self) -> Bool:
        """Check for possible input. Use next_view() to confirm clean EOF."""
        return not self._failed and self._lines.has_more()

    def header(self) -> ref[self] AlignmentHeader:
        """Borrow the header and ordered reference dictionary."""
        return self._header

    def next_view(
        mut self,
    ) raises ParseError -> Optional[
        AlignmentView[type_of(self._lines.buffer.view()).origin]
    ]:
        """Borrow one row or return None at clean EOF."""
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
                var layout = scan(line, self._header, self._require_dictionary)
                self._number += 1
                self._failed = False
                return AlignmentView(line, layout, line)
        except e:
            raise ParseError(String(e), self._number + 1, number, pos)
        self._failed = False
        return None

    def read_decoded_into(
        mut self, mut record: DecodedAlignment
    ) raises ParseError -> Bool:
        """Replace the decoded owner on success. Preserve it on EOF or error."""
        if case .some(row) = self.next_view():
            record.replace(row)
            return True
        return False

    def next_record(mut self) raises ParseError -> Optional[AlignmentRecord]:
        """Return an independent alignment or None at clean EOF."""
        if case .some(row) = self.next_view():
            return row.to_record()
        return None

    def read_into(
        mut self, mut record: AlignmentRecord
    ) raises ParseError -> Bool:
        """Preserve the previous record on EOF or error."""
        if case .some(row) = self.next_view():
            record._replace(row)
            return True
        return False

    def views(mut self) -> _Views[Self.R, origin_of(self)]:
        """Iterate borrowed alignments. Report a parse error and stop."""
        return _Views(Pointer(to=self))

    def records(mut self) -> _Records[Self.R, origin_of(self)]:
        """Iterate owned alignments. Report a parse error and stop."""
        return _Records(self.views())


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


@fieldwise_init
struct _Records[R: Reader, o: MutOrigin](IterableOwned, Iterator):
    comptime Element = AlignmentRecord
    comptime IteratorOwnedType = Self
    var cursor: _Views[Self.R, Self.o]

    def __iter__(var self) -> Self:
        return self^

    def __next__(mut self) raises StopIteration -> AlignmentRecord:
        return self.cursor.__next__().to_record()
