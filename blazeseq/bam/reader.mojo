"""Sequential and indexed BAM input."""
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
from blazeseq.alignment.reader import _AlignmentReader, _IndexSource
from blazeseq.alignment.cursor import _QuerySource, _Query
from blazeseq.alignment.query import _PlanStorage, AlignmentQueryPlan
from blazeseq.alignment import AlignmentView, AlignmentRecord, AlignmentHeader
from blazeseq.alignment.record import _Slice, _Packed
from blazeseq.alignment.fields import BAM, _CHECKED_BAM, _le32
from blazeseq.errors import ParseError, _report_diagnostic
from blazeseq.bam.decode import _BamBounds
from blazeseq.sam.scan import add_header_line
from std.pathlib import Path
from .batch import _Batches


struct BamReader[R: Reader = BgzfReader[FileReader]](
    Seekable where _indexed[R],
    Tellable where _positioned[R],
    _AlignmentReader,
    _IndexSource where _positioned[R],
    _QuerySource where _indexed[R],
):
    """Read BGZF-compressed BAM from a path or an injected compressed source.

    Encoded rows check field bounds and defer content checks to accessors.
    Decoded reads validate the entire alignment before replacing the owner.
    """

    comptime encoding = BAM
    comptime Position = VirtualOffset
    comptime _HeaderOrigin[o: MutOrigin] = origin_of(
        Span[Self, o]()[0]._header._bytes[0],
        Span[Self, o]()[0]._header._locations[0],
    )
    comptime _Row[o: MutOrigin, decoded: Bool] = AlignmentView[
        type_of(Span[Self, o]()[0]._buffer.view()).origin,
        Self._HeaderOrigin[o],
        _CHECKED_BAM if decoded else BAM,
    ]

    var _buffer: BufferedReader[Self.R]
    var _header: AlignmentHeader
    var _maximum: Int
    var _number: Int
    var _failed: Bool
    var _first: VirtualOffset
    var _batch_workers: Int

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
            workers: Compute budget including the caller, from 1 to 64.
                Parallel BGZF input uses one additional feeder thread.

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
        workers: Int = 1,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
        max_header_bytes: Int = MAX_CAPACITY,
    ) raises:
        """Read inflated BAM including its header.

        workers controls decoded batch traversal for plain byte sources.
        A BGZF source provides its own worker count.
        """
        if (
            capacity <= 0
            or max_capacity < capacity
            or max_capacity < 32
            or max_header_bytes < 12
        ):
            raise Error("Invalid BAM capacity")
        if workers < 1 or workers > 64:
            raise Error("Expected 1 to 64 batch workers")
        comptime if conforms_to(Self.R, _BgzfSource):
            self._batch_workers = decoded.workers()
        else:
            self._batch_workers = workers
        self._buffer = BufferedReader(decoded^, capacity)
        self._header = AlignmentHeader()
        self._header._sam = False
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
            workers: Compute budget including the caller, from 1 to 64.
                Parallel BGZF input uses one additional feeder thread.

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

    def workers(self) -> Int where conforms_to(Self.R, _BgzfSource):
        """Return the compute budget including the caller."""
        return self._buffer.source.workers()

    def backend(self) -> BgzfBackend where conforms_to(Self.R, _BgzfSource):
        """Report the resolved BGZF decoder.

        Returns:
            The active libdeflate or zlib backend.
        """
        return self._buffer.source.backend()

    def _first_offset(self) -> VirtualOffset:
        return self._first

    def tell(self) -> VirtualOffset where _positioned[Self.R]:
        """Return the next BAM record position, accounting for unread bytes."""
        return self._buffer.source._tell(len(self._buffer))

    def _last_byte(self) -> VirtualOffset where _indexed[Self.R]:
        return self._buffer.source._tell(len(self._buffer) + 1)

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

    def header(ref[_] self) -> ref[self] AlignmentHeader:
        """Borrow the header and ordered reference dictionary."""
        return self._header

    @inline(.never)
    def _refill(mut self, n: Int, limit: Int) raises:
        # Keep only the incomplete word or body. Grow geometrically, as bytes
        # arrive, so an untrusted size prefix cannot force a large allocation.
        while len(self._buffer) < n:
            if self._buffer.is_eof():
                raise Error("Truncated BAM input")
            if len(self._buffer) == self._buffer.capacity():
                self._buffer.grow_buffer(self._buffer.capacity(), limit)
            _ = self._buffer.compact_and_fill()

    @inline(.always)
    def _ensure(mut self, n: Int, limit: Int) raises:
        if n > limit:
            raise Error("BAM field exceeds capacity")
        if len(self._buffer) < n:
            self._refill(n, limit)

    @inline(.always)
    def _word(mut self) raises -> Int:
        self._ensure(4, 4)
        return _le32(self._buffer.take(4), 0)

    def _read_header(mut self, limit: Int) raises:
        if self._word() != 0x014D4142:
            raise Error("Invalid BAM magic")
        var size = self._word()
        self._ensure(size, limit - 12)
        var text = self._buffer.take(size)
        self._header._bytes.extend(text)
        self._header._text_end = size
        var i = 0
        # Only trailing NULs are padding. Never treat an embedded NUL
        # as a line separator or silently drop a suffix of the dictionary.
        var end_text = size
        while end_text and not text[end_text - 1]:
            end_text -= 1
        while i < end_text:
            var j = i
            while j < end_text and text[j] != 10:
                if not text[j]:
                    raise Error("Nonterminal BAM header padding")
                j += 1
            var end = j
            if end > i and text[end - 1] == 13:
                end -= 1
            if end > i:
                add_header_line(self._header, text[i:end], i)
            i = j + 1
        var count = self._word()
        var has_sq = self._header.reference_count() > 0
        if (has_sq and count != self._header.reference_count()) or count > (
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
            var name = StringSpan(unsafe_from_utf8=data[: length - 1])
            var start = len(self._header._bytes)
            if has_sq:
                if self._header.reference(idx).value().name != name:
                    raise Error("Conflicting BAM reference dictionaries")
            else:
                self._header._bytes.extend(name.as_bytes())
            var bases = self._word()
            if has_sq:
                if self._header.lengths[idx] != bases:
                    raise Error("Conflicting BAM reference dictionaries")
            else:
                self._header._add_reference(
                    _Slice(start, start + length - 1), bases
                )

    @inline(.always)
    def _next_body(mut self) raises -> Optional[type_of(self._buffer.view())]:
        """Frame one contiguous body. Only EOF before a length is clean."""
        if not len(self._buffer):
            if self._buffer.is_eof() or not self._buffer.compact_and_fill():
                return None
        var size = self._word()
        if size < 32 or size > 2147483647:
            raise Error("Invalid BAM record size")
        # Consume the prefix separately so a body exactly at the limit fits.
        self._ensure(size, self._maximum)
        return self._buffer.take(size)

    def next_view[
        o: MutOrigin
    ](ref[o] self,) raises ParseError -> Optional[Self._Row[o, False]]:
        """Borrow a bounded row. Field access checks its contents."""
        return self._next_view[False]()

    def _next_view[
        decoded: Bool, o: MutOrigin
    ](ref[o] self) raises ParseError -> Optional[Self._Row[o, decoded]]:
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
            guard case .some(data) = self._next_body() else:
                self._failed = False
                return None
            var bounds = _BamBounds.scan(data)
            var names, locations = self._header._dictionary()
            var row = Self._Row[o, False](
                data,
                _Packed[Self._HeaderOrigin[o]](bounds, locations),
                names,
            )
            var result: Self._Row[o, decoded]
            comptime if decoded:
                var layout = row._checked_layout()
                result = rebind[Self._Row[o, decoded]](
                    Self._Row[o, True](data, layout, names)
                )
            else:
                result = rebind[Self._Row[o, decoded]](row)
            self._number += 1
            self._failed = False
            return result
        except e:
            raise ParseError(String(e), self._number + 1, 0, pos)

    def read_into(
        mut self, mut record: DecodedAlignment
    ) raises ParseError -> Bool:
        """Replace the decoded owner on success. Preserve it on EOF or error."""
        guard case .some(row) = self._next_view[True]() else:
            return False
        row._store_checked(record)
        return True

    def read_into(
        mut self, mut record: AlignmentRecord[Self.encoding]
    ) raises ParseError -> Bool:
        """Preserve the previous record on EOF or error."""
        guard case .some(row) = self.next_view() else:
            return False
        record.replace(row)
        return True

    def batches[
        decoded: Bool = False
    ](var self, *, max_records: Int = 4096) raises -> _Batches[Self.R, decoded]:
        """Consume this reader for ordered, retainable batches.

        Use reader^.batches() for encoded views or
        reader^.batches[decoded=True]() for fully decoded rows.
        max_records is a positive upper bound. Batches may be shorter.
        N workers includes the caller and N-1 pool threads. Parallel
        BGZF input uses one additional feeder thread.
        Retain whole batches by moving them. Each row borrows its batch.
        """
        return _Batches[Self.R, decoded](self^, max_records)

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
    ) raises StopIteration -> BamReader[Self.R]._Row[Self.o, False]:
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


comptime BamQuery[
    R: Reader, o: MutOrigin, P: _PlanStorage = AlignmentQueryPlan
] where _indexed[R] = _Query[BamReader[R], o, P]
