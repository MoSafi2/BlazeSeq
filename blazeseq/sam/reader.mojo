"""Sequential SAM input and indexed reads over BGZF."""

from std.builtin.rebind import downcast

from blazeseq.CONSTS import DEFAULT_CAPACITY, MAX_CAPACITY
from blazeseq.alignment import AlignmentHeader
from blazeseq.alignment.cursor import _Query, _QuerySource
from blazeseq.alignment.fields import SAM
from blazeseq.alignment.query import AlignmentQueryPlan, _PlanStorage
from blazeseq.alignment.reader import _AlignmentReader, _Checked, _IndexSource
from blazeseq.errors import ParseError
from blazeseq.io import (
    BgzfBackend,
    BgzfDecoder,
    BufferedReader,
    GzipDecoder,
    LineIterator,
    Readable,
    Seekable,
    Tellable,
    VirtualOffset,
)
from blazeseq.io.bgzf import _BgzfSource, _indexed, _positioned

from blazeseq.alignment.batches import _RowBatches
from .record import SamRecord, SamView
from .scan import add_header_line, scan

comptime SamQuery[
    R: Readable, o: MutOrigin, P: _PlanStorage = AlignmentQueryPlan
] where _indexed[R] = _Query[SamReader[R], o, P]
"""Cursor for indexed SAM regions that borrows a seekable reader."""


struct SamReader[R: Readable = GzipDecoder[]](
    Seekable where _indexed[R],
    Tellable where _positioned[R],
    _AlignmentReader,
    _IndexSource where _positioned[R],
    _QuerySource where _indexed[R],
):
    """Read SAM text as borrowed rows, owned records or batches.

    A malformed optional tag can pass `next_record()` and then raise during
    `tag()` or `validate()`.

    Mandatory fields are checked on read. Auxiliary values are checked on
    access. Decoded reads validate the entire alignment.

    Use next_view() to inspect a row, next_record() to keep its original
    encoding or next_decoded() to edit it. Use open_bgzf() for indexed
    access to BGZF-compressed SAM. Batch traversal consumes the reader.

    ```mojo
    from blazeseq import SamReader

    var reader = SamReader("reads.sam")
    while case .some(row) = reader.next_view():
        print(row.qname(), row.flags())
    ```
    """

    # Compile-time members
    comptime encoding = SAM
    """SAM text encoding used by generic alignment consumers."""
    comptime Record = SamRecord
    """Owned record type returned by next_record()."""
    comptime Position = VirtualOffset
    """Offset type for positioned input."""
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
        """Take ownership of a byte source for SAM input.

        Args:
            reader: Input stream positioned at the first byte.
            capacity: Initial input buffer size in bytes.
            max_capacity: Buffer growth limit in bytes.
            max_header_bytes: Upper bound on the SAM header size.
            require_dictionary: Require named references to resolve against
                the sequence dictionary.

        Raises:
            Error: Invalid settings or failure to initialize the input stream.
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
        out self: SamReader[GzipDecoder[]],
        path: String,
        *,
        threads: Int = 1,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
        max_header_bytes: Int = MAX_CAPACITY,
        require_dictionary: Bool = False,
    ) raises:
        """Open a plain or gzip-compressed SAM file.

        Args:
            path: Input filename. Compression is detected from the contents.
            threads: Decompression budget. One selects serial input.
            capacity: Initial input buffer size in bytes.
            max_capacity: Buffer growth limit in bytes.
            max_header_bytes: Upper bound on the SAM header size.
            require_dictionary: Require named references to resolve against
                the sequence dictionary.

        Raises:
            Error: Invalid settings or failure to initialize the input stream.
        """
        self = type_of(self)(
            GzipDecoder(path, threads=threads),
            capacity=capacity,
            max_capacity=max_capacity,
            max_header_bytes=max_header_bytes,
            require_dictionary=require_dictionary,
        )

    def __init__(
        out self: SamReader[GzipDecoder[]],
        var file: FileHandle,
        *,
        threads: Int = 1,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
        max_header_bytes: Int = MAX_CAPACITY,
        require_dictionary: Bool = False,
    ) raises:
        """Take ownership and detect plain or gzip input at the current position.
        """
        self = type_of(self)(
            GzipDecoder(file^, threads=threads),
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
    ) raises -> SamReader[BgzfDecoder[]]:
        """Open BGZF-compressed SAM with virtual offsets for indexed queries.

        Use a matching sidecar built for this exact compressed file.
        For plain SAM or ordinary gzip, use SamReader for sequential reading.

        ```mojo
        from blazeseq import SamReader, Index, Region

        var reader = SamReader.open_bgzf("reads.sam.gz")
        var index = Index.discover("reads.sam.gz")
        var hits = reader.query(index, Region("chr1", 0, 100))
        while case .some(row) = hits.next_view():
            print(row.qname())
        ```
        """
        return SamReader(
            BgzfDecoder(open(path, "r"), backend=backend, workers=workers),
            capacity=capacity,
            max_capacity=max_capacity,
            max_header_bytes=max_header_bytes,
            require_dictionary=require_dictionary,
        )

    @staticmethod
    def open_bgzf(
        var file: FileHandle,
        *,
        backend: BgzfBackend = .auto,
        workers: Int = 1,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
        max_header_bytes: Int = MAX_CAPACITY,
        require_dictionary: Bool = False,
    ) raises -> SamReader[BgzfDecoder[]]:
        """Take ownership of a BGZF SAM file and retain virtual offsets."""
        return SamReader(
            BgzfDecoder(file^, backend=backend, workers=workers),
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
        """Consume the remaining SAM rows in order as native text batches.

        Each row borrows its batch. Use decoded_batches() for decoded fields.
        The final batch may be shorter than max_records.

        ```mojo
        from blazeseq import SamReader

        var reader = SamReader("reads.sam")
        var stream = reader^.batches(max_records=512)
        while case .some(batch) = stream.next_batch():
            print(len(batch), batch.encoded_size())
        ```
        """
        var h = self.header().copy()
        return _RowBatches[Self, False](self^, h^, max_records)

    def decoded_batches(
        var self, *, max_records: Int = 4096
    ) raises -> _RowBatches[Self, True]:
        """Consume the remaining input as validated, decoded batches in file
        order. Retain the batch to keep its borrowed rows available.
        """
        var h = self.header().copy()
        return _RowBatches[Self, True](self^, h^, max_records)

    def backend(self) -> BgzfBackend where conforms_to(Self.R, _BgzfSource):
        """Report which BGZF decompression backend is active."""
        return self._lines.buffer.source.backend()

    def workers(self) -> Int where conforms_to(Self.R, _BgzfSource):
        """Return the worker count used by the BGZF source."""
        return self._lines.buffer.source.workers()

    def missing_eof_marker(self) -> Bool where conforms_to(Self.R, _BgzfSource):
        """Report clean exhaustion without a terminal empty BGZF member. Check
        after reading to EOF. False earlier cannot confirm a terminator. Decode
        errors propagate separately.
        """
        return (
            not self._failed and self._lines.buffer.source.missing_eof_marker()
        )
