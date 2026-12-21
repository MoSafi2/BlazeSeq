"""Sequential BAM decoding over BGZF input."""
from blazeseq.io import (
    BgzfBackend,
    BgzfReader,
    VirtualOffset,
    BufferedReader,
    Reader,
    FileReader,
)
from blazeseq.CONSTS import DEFAULT_CAPACITY, MAX_CAPACITY
from blazeseq.alignment.decoded import DecodedAlignment, _DecodedReader
from blazeseq.alignment import AlignmentView, AlignmentRecord, AlignmentHeader
from blazeseq.alignment.fields import BAM, _le32
from blazeseq.errors import ParseError, _report_diagnostic
from blazeseq.bam.decode import decode
from blazeseq.sam.scan import add_header_line
from .index import BamRegion, BamIndex, _Interval, _Chunk, _merge
from std.pathlib import Path


struct BamReader[R: Reader = FileReader](_DecodedReader):
    """Read BGZF-compressed BAM from a path or an injected compressed source."""

    var _buffer: BufferedReader[BgzfReader[Self.R]]
    var _header: AlignmentHeader
    var _maximum: Int
    var _number: Int
    var _failed: Bool
    var _path: String
    var _index: Optional[BamIndex]
    var _first: VirtualOffset

    def __init__(
        out self,
        var source: Self.R,
        *,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
        max_header_bytes: Int = MAX_CAPACITY,
        backend: BgzfBackend = .auto,
        workers: Int = 1,
    ) raises:
        """Read BGZF-compressed BAM from a byte source.

        Args:
            source: Reader supplying compressed BAM data.
            capacity: Initial decoded buffer size in bytes.
            max_capacity: Maximum BAM record body size in bytes.
            max_header_bytes: Header limit including the reference dictionary.
            backend: BGZF decoder choice. Automatic selection prefers libdeflate.
            workers: Maximum parallel BGZF decoder tasks, from 1 to 64.

        Raises:
            On invalid limits, decoder initialization failure or header errors.
        """
        if (
            capacity <= 0
            or max_capacity < capacity
            or max_capacity < 32
            or max_header_bytes < 12
        ):
            raise Error("Invalid BAM capacity")
        self._buffer = BufferedReader(
            BgzfReader(source^, backend=backend, workers=workers), capacity
        )
        self._header = AlignmentHeader()
        self._maximum = max_capacity
        self._number = 0
        self._failed = False
        self._path = String()
        self._index = None
        self._first = VirtualOffset(0)
        self._read_header(max_header_bytes)
        self._first = self.tell()

    def __init__(
        out self: BamReader[FileReader],
        path: String,
        *,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
        max_header_bytes: Int = MAX_CAPACITY,
        backend: BgzfBackend = .auto,
        workers: Int = 1,
    ) raises:
        """Open a BAM path and validate its header before reading records.

        Args:
            path: Path to the BAM input.
            capacity: Initial decoded buffer size in bytes.
            max_capacity: Maximum BAM record body size in bytes.
            max_header_bytes: Header limit including the reference dictionary.
            backend: BGZF decoder choice. Automatic selection prefers libdeflate.
            workers: Maximum parallel BGZF decoder tasks, from 1 to 64.

        Raises:
            On invalid limits, decoder initialization failure or header errors.
        """
        self = type_of(self)(
            FileReader(Path(path)),
            capacity=capacity,
            max_capacity=max_capacity,
            max_header_bytes=max_header_bytes,
            backend=backend,
            workers=workers,
        )
        self._path = path.copy()

    def load_index(mut self, path: String) raises:
        """Attach an explicit BAI or CSI file in header dictionary order."""
        var idx = BamIndex(path)
        if len(idx) != len(self._header.names):
            raise Error("BAM index reference count mismatch")
        self._index = idx^

    def _ensure_index(mut self) raises:
        if self._index:
            return
        if self._path:
            for suffix in [".csi", ".bai"]:
                var path = self._path + suffix
                if Path(path).exists():
                    self.load_index(path)
                    return
        raise Error("BAM index unavailable. Use load_index(path)")

    def query(
        mut self, name: String, start: Int, end: Int
    ) raises -> BamQuery[Self.R, origin_of(self)]:
        """Select overlaps with one zero-based, half-open interval."""
        var windows = List[BamRegion]()
        windows.append(BamRegion(name.copy(), start, end))
        return self.query_many(windows)

    def query_many(
        mut self, regions: List[BamRegion]
    ) raises -> BamQuery[Self.R, origin_of(self)]:
        """Visit the union of intervals in file order, once per record."""
        self._ensure_index()
        var windows = List[_Interval]()
        var chunks = List[_Chunk]()
        for r in regions:
            var id = self._header.reference_id(r.name).or_else(-1)
            if id < 0 or r.start < 0 or r.end < r.start:
                raise Error("Unknown reference or invalid BAM interval")
            if r.end > r.start:
                var window = _Interval(id, r.start, r.end)
                self._index.value()._select(window, chunks)
                windows.append(window)
        _merge(chunks)
        return BamQuery(Pointer(to=self), chunks^, windows^, 0, False, 0)

    def query_unmapped(
        mut self, *, include_placed: Bool = False
    ) raises -> BamQuery[Self.R, origin_of(self)]:
        """Read the unplaced tail or scan all flag-unmapped rows if requested.
        """
        var start = self._first.packed
        if not include_placed:
            self._ensure_index()
            start = max(start, self._index.value()._last)
        var chunks = List[_Chunk]()
        chunks.append(_Chunk(start, ~UInt64(0)))
        return BamQuery(
            Pointer(to=self),
            chunks^,
            List[_Interval](),
            0,
            False,
            2 if include_placed else 1,
        )

    def workers(self) -> Int:
        """Return the configured BGZF decoder task limit."""
        return self._buffer.source.workers()

    def backend(self) -> BgzfBackend:
        """Report the resolved BGZF decoder.

        Returns:
            The active libdeflate or zlib backend.
        """
        return self._buffer.source.backend()

    def tell(self) -> VirtualOffset:
        """Return the next BAM record position, accounting for unread bytes."""
        return self._buffer.source._tell(len(self._buffer))

    def seek(mut self, position: VirtualOffset) raises:
        """Resume at a saved record boundary. Diagnostic counts restart here."""
        if position.packed < self._first.packed:
            raise Error("Cannot seek into the BAM header")
        self._failed = True
        self._buffer._after_seek(0)
        self._buffer.source.seek(position)
        self._number = 0
        self._failed = False

    def has_more(self) -> Bool:
        """Check for possible input. Use next_view() to confirm clean EOF."""
        return not self._failed and (
            len(self._buffer) > 0 or not self._buffer.is_eof()
        )

    def missing_eof_marker(self) -> Bool:
        """Report clean exhaustion without a terminal empty BGZF member."""
        return not self._failed and self._buffer.source.missing_eof_marker()

    def header(self) -> ref[self] AlignmentHeader:
        """Borrow the header and ordered reference dictionary."""
        return self._header

    def _ensure(mut self, n: Int, limit: Int) raises:
        if n > limit:
            raise Error("BAM field exceeds capacity")
        while len(self._buffer) < n:
            if self._buffer.is_eof():
                raise Error("Truncated BAM input")
            if len(self._buffer) == self._buffer.capacity():
                self._buffer.grow_buffer(self._buffer.capacity(), limit)
            _ = self._buffer.compact_and_fill()

    def _word(mut self) raises -> Int:
        self._ensure(4, 4)
        return _le32(self._buffer.take(4), 0)

    def _read_header(mut self, limit: Int) raises:
        if self._word() != 0x014D4142:
            raise Error("Invalid BAM magic")
        var size = self._word()
        self._ensure(size, limit - 12)
        var text = self._buffer.take(size)
        var i = 0
        while i < len(text) and text[i]:
            var j = i
            while j < len(text) and text[j] != 10 and text[j]:
                j += 1
            var end = j
            if end > i and text[end - 1] == 13:
                end -= 1
            if end > i:
                add_header_line(self._header, text[i:end])
            i = j + 1
        var count = self._word()
        var has_sq = len(self._header.names) > 0
        if (has_sq and count != len(self._header.names)) or count > (
            limit - size - 12
        ) // 10:
            raise Error("Invalid BAM reference count")
        for idx in range(count):
            var length = self._word()
            if (
                length < 2
                or length > limit - self._buffer.stream_position() - 4
            ):
                raise Error("Invalid BAM reference name length")
            self._ensure(length, limit)
            var data = self._buffer.take(length)
            if data[length - 1] != 0:
                raise Error("Unterminated BAM reference name")
            for c in data[: length - 1]:
                if c < 33 or c > 126:
                    raise Error("Invalid BAM reference name")
            var name = String(unsafe_from_utf8=data[: length - 1])
            var bases = self._word()
            if has_sq:
                if (
                    self._header.names[idx] != name
                    or self._header.lengths[idx] != bases
                ):
                    raise Error("Conflicting BAM reference dictionaries")
            else:
                self._header._add_reference(name^, bases)

    def next_view(
        mut self,
    ) raises ParseError -> Optional[
        AlignmentView[
            type_of(self._buffer.view()).origin,
            type_of(Span(self._header._bytes)).origin,
            BAM,
        ]
    ]:
        """Borrow one row or return None at clean EOF."""
        var pos = Int64(self._buffer.stream_position())
        if self._failed:
            raise ParseError(
                "BAM reader stopped after an earlier failure",
                self._number + 1,
                0,
                pos,
            )
        self._failed = True
        try:
            if not len(self._buffer) and not self._buffer.is_eof():
                _ = self._buffer.compact_and_fill()
            if not len(self._buffer):
                self._failed = False
                return None
            var size = self._word()
            if size < 32 or size > 2147483647:
                raise Error("Invalid BAM record size")
            self._ensure(size, self._maximum)
            var data = self._buffer.take(size)
            var layout = decode(data, self._header)
            self._number += 1
            self._failed = False
            return AlignmentView[
                type_of(data).origin,
                type_of(Span(self._header._bytes)).origin,
                BAM,
            ](data, layout, Span(self._header._bytes))
        except e:
            raise ParseError(String(e), self._number + 1, 0, pos)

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
    var src: Pointer[BamReader[Self.R], Self.o]

    def __iter__(var self) -> Self:
        return self^

    def __next__(
        mut self,
    ) raises StopIteration -> AlignmentView[
        type_of(self.src[]._buffer.view()).origin,
        type_of(Span(self.src[]._header._bytes)).origin,
        BAM,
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


@fieldwise_init
struct BamQuery[R: Reader, o: MutOrigin](_DecodedReader):
    """Borrow a BAM reader while traversing indexed chunks in file order."""

    var _src: Pointer[BamReader[Self.R], Self.o]
    var _chunks: List[_Chunk]
    var _windows: List[_Interval]
    var _i: Int
    var _started: Bool
    var _mode: Int

    def next_view(
        mut self,
    ) raises ParseError -> Optional[
        AlignmentView[
            type_of(self._src[]._buffer.view()).origin,
            type_of(Span(self._src[]._header._bytes)).origin,
            BAM,
        ]
    ]:
        """Return the next matching borrowed alignment or propagate errors."""
        while self._i < len(self._chunks):
            var chunk = self._chunks[self._i]
            if not self._started:
                try:
                    self._src[].seek(VirtualOffset(chunk.start))
                except e:
                    raise ParseError(String(e), 1, 0, 0)
                self._started = True
            if self._src[].tell().packed >= chunk.end:
                self._started = False
                self._i += 1
                continue
            if case .some(row) = self._src[].next_view():
                var id = row.reference_id().or_else(-1)
                if self._mode == 1:
                    if id < 0:
                        return row
                elif self._mode == 2:
                    if row.flags().is_unmapped():
                        return row
                else:
                    var pos = row.position().or_else(-1)
                    for w in self._windows:
                        if (
                            id == w.id
                            and pos >= 0
                            and pos < w.end
                            and row.overlap_end().or_else(-1) > w.start
                        ):
                            return row
            elif chunk.end == ~UInt64(0):
                self._i += 1
            else:
                raise ParseError("Unexpected EOF within indexed chunk", 1, 0, 0)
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
        """Copy the next matching alignment into independent storage."""
        if case .some(row) = self.next_view():
            return row.to_record()
        return None

    def __iter__(var self) -> Self:
        return self^

    def __next__(
        mut self,
    ) raises StopIteration -> AlignmentView[
        type_of(self._src[]._buffer.view()).origin,
        type_of(Span(self._src[]._header._bytes)).origin,
        BAM,
    ]:
        try:
            if case .some(row) = self.next_view():
                return row
        except err:
            _report_diagnostic(err)
        raise StopIteration()
