"""Sequential BAM decoding over BGZF input."""
from blazeseq.io import (
    BgzfBackend,
    BgzfReader,
    VirtualOffset,
    BufferedReader,
    Reader,
    Tellable,
    Seekable,
    FileReader,
)
from blazeseq.io.bgzf import _positioned, _indexed, _BgzfSource
from blazeseq.CONSTS import DEFAULT_CAPACITY, MAX_CAPACITY
from blazeseq.alignment.decoded import DecodedAlignment
from blazeseq.alignment.reader import _AlignmentReader
from blazeseq.alignment import AlignmentView, AlignmentRecord, AlignmentHeader
from blazeseq.alignment.fields import BAM, _le32
from blazeseq.errors import ParseError, _report_diagnostic
from blazeseq.bam.decode import decode
from blazeseq.sam.scan import add_header_line
from .index import BamRegion, BamIndex
from blazeseq.alignment.query import AlignmentQueryPlan, _PlanStorage
from std.pathlib import Path


struct BamReader[R: Reader = BgzfReader[FileReader]](
    Seekable where _indexed[R],
    Tellable where _positioned[R],
    _AlignmentReader,
):
    """Read BGZF-compressed BAM from a path or an injected compressed source."""

    comptime Position = VirtualOffset
    var _buffer: BufferedReader[Self.R]
    var _header: AlignmentHeader
    var _maximum: Int
    var _number: Int
    var _failed: Bool
    var _first: VirtualOffset

    def __init__[
        S: Reader
    ](
        out self: BamReader[BgzfReader[S]],
        var source: S,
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
        self = type_of(self)(
            decoded=BgzfReader(source^, backend=backend, workers=workers),
            capacity=capacity,
            max_capacity=max_capacity,
            max_header_bytes=max_header_bytes,
        )

    def __init__(
        out self,
        *,
        var decoded: Self.R,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
        max_header_bytes: Int = MAX_CAPACITY,
    ) raises:
        """Read already decompressed BAM bytes, including the BAM header."""
        if (
            capacity <= 0
            or max_capacity < capacity
            or max_capacity < 32
            or max_header_bytes < 12
        ):
            raise Error("Invalid BAM capacity")
        self._buffer = BufferedReader(decoded^, capacity)
        self._header = AlignmentHeader()
        self._maximum = max_capacity
        self._number = 0
        self._failed = False
        self._first = VirtualOffset(0)
        self._read_header(max_header_bytes)
        comptime if _positioned[Self.R]:
            self._first = self.tell()

    def __init__(
        out self: BamReader[BgzfReader[FileReader]],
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

    def query(
        mut self, index: BamIndex, name: String, start: Int, end: Int
    ) raises -> BamQuery[Self.R, origin_of(self)] where (
        _indexed[Self.R]
    ) else "BAM queries require seekable BGZF input":
        """Select overlaps with one zero-based, half-open interval."""
        return self.query(index, BamRegion(name.copy(), start, end))

    def query(
        mut self, index: BamIndex, region: BamRegion
    ) raises -> BamQuery[Self.R, origin_of(self)] where (
        _indexed[Self.R]
    ) else "BAM queries require seekable BGZF input":
        """Build a private plan and traverse its matching records."""
        var plan = index.plan(self._header, region)
        return BamQuery(Pointer(to=self), plan^, 0, False)

    def query_many(
        mut self, index: BamIndex, regions: List[BamRegion]
    ) raises -> BamQuery[Self.R, origin_of(self)] where (
        _indexed[Self.R]
    ) else "BAM queries require seekable BGZF input":
        """Visit the union of intervals in file order, once per record."""
        var plan = index.plan(self._header, regions)
        return BamQuery(Pointer(to=self), plan^, 0, False)

    def query_unmapped(
        mut self, index: BamIndex, *, include_placed: Bool = False
    ) raises -> BamQuery[Self.R, origin_of(self)] where (
        _indexed[Self.R]
    ) else "BAM queries require seekable BGZF input":
        """Read the unplaced tail or scan all flag-unmapped rows if requested.
        """
        index._check(self._header)
        var plan = index.plan_unmapped(include_placed=include_placed)
        return BamQuery(Pointer(to=self), plan^, 0, False)

    def execute(
        mut self, plan: AlignmentQueryPlan
    ) raises -> BamQuery[Self.R, origin_of(self), type_of(plan._view())] where (
        _indexed[Self.R]
    ) else "BAM queries require seekable BGZF input":
        """Borrow a plan built for this exact BAM and reposition this reader on iteration.
        """
        if plan._reference_count != len(self._header.names):
            raise Error("BAM plan reference count mismatch")
        return BamQuery(Pointer(to=self), plan._view(), 0, False)

    def workers(self) -> Int where conforms_to(Self.R, _BgzfSource):
        """Return the configured BGZF decoder task limit."""
        return self._buffer.source.workers()

    def backend(self) -> BgzfBackend where conforms_to(Self.R, _BgzfSource):
        """Report the resolved BGZF decoder.

        Returns:
            The active libdeflate or zlib backend.
        """
        return self._buffer.source.backend()

    def tell(self) -> VirtualOffset where _positioned[Self.R]:
        """Return the next BAM record position, accounting for unread bytes."""
        return self._buffer.source._tell(len(self._buffer))

    def seek(mut self, position: VirtualOffset) raises where _indexed[Self.R]:
        """Resume at a saved record boundary. Diagnostic counts restart here."""
        if position.packed < self._first.packed:
            raise Error("Cannot seek into the BAM header")
        self._failed = True
        self._buffer._after_seek(0)
        self._buffer.source.seek(rebind[Self.R.Position](position))
        self._number = 0
        self._failed = False

    def has_more(self) -> Bool:
        """Check for possible input. Use next_view() to confirm clean EOF."""
        return not self._failed and (
            len(self._buffer) > 0 or not self._buffer.is_eof()
        )

    def missing_eof_marker(self) -> Bool where conforms_to(Self.R, _BgzfSource):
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

    def read_into(
        mut self, mut record: DecodedAlignment
    ) raises ParseError -> Bool:
        """Replace the decoded owner on success. Preserve it on EOF or error."""
        guard case .some(row) = self.next_view() else:
            return False
        record.replace(row)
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
struct BamQuery[R: Reader, o: MutOrigin, P: _PlanStorage = AlignmentQueryPlan](
    _AlignmentReader
) where _indexed[R]:
    """Borrow a BAM reader while traversing indexed chunks in file order."""

    var _src: Pointer[BamReader[Self.R], Self.o]
    var _plan: Self.P
    var _i: Int
    var _started: Bool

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
        while case .some(chunk) = self._plan._chunk(
            self._i, self._src[]._first.packed
        ):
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
                if self._plan._matches(row):
                    return row
            elif chunk.end == ~UInt64(0):
                self._i += 1
            else:
                raise ParseError("Unexpected EOF within indexed chunk", 1, 0, 0)
        return None

    def read_into(
        mut self, mut record: DecodedAlignment
    ) raises ParseError -> Bool:
        """Replace the decoded owner on success. Preserve it on EOF or error."""
        guard case .some(row) = self.next_view() else:
            return False
        record.replace(row)
        return True

    def read_into(
        mut self, mut record: AlignmentRecord
    ) raises ParseError -> Bool:
        """Preserve the previous record on EOF or error."""
        guard case .some(row) = self.next_view() else:
            return False
        record.replace(row)
        return True

    def views(mut self) -> _QueryViews[Self.R, Self.o, origin_of(self), Self.P]:
        """Borrow this cursor to iterate matching alignments."""
        return _QueryViews(Pointer(to=self))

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


@fieldwise_init
struct _QueryViews[
    R: Reader, reader: MutOrigin, cursor: MutOrigin, P: _PlanStorage
](Movable) where _indexed[R]:
    var src: Pointer[BamQuery[Self.R, Self.reader, Self.P], Self.cursor]

    def __iter__(var self) -> Self:
        return self^

    def __next__(
        mut self,
    ) raises StopIteration -> type_of(self.src[].__next__()):
        return self.src[].__next__()
