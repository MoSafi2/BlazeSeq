from blazeseq.errors import ParseContext, ParseError, _report_diagnostic
from blazeseq.io.fields import field_error
from blazeseq.io.readers import Readable
from blazeseq.io.compression import GzipDecoder
from blazeseq.CONSTS import DEFAULT_CAPACITY, MAX_CAPACITY

from blazeseq.errors import FastxErrorCode
from blazeseq.utils import _check_ascii, _strip_spaces, memchr, is_posix_space
from blazeseq.fasta.record import FastaRecord, FastaView
from blazeseq.io.buffered import LineIterator
from std.collections.string import StringSpan


struct FastaReader[
    R: Readable = GzipDecoder[],
    check_ascii: Bool = False,
    strict: Bool = False,
](Movable):
    """Read a complete FASTA record or stream a long sequence in chunks.

    Use next_view() for a contiguous sequence that fits in memory. For larger
    references, consume next_chunk() through None after each next_header().
    Each chunk borrows the input buffer. Call skip_sequence() to skip the rest.

    ```mojo
    from blazeseq import FastaReader

    var reader = FastaReader("reference.fa")
    while case .some(header) = reader.next_header():
        print(header)
        var bases = 0
        while case .some(chunk) = reader.next_chunk():
            bases += len(chunk)
        print(bases)
    ```
    """

    var lines: LineIterator[Self.R]
    """Buffered source used to read headers and sequence lines."""
    var scratch: List[Byte]
    """Reusable bytes backing the current assembled record."""
    var number: Int
    """Running record count for diagnostics."""
    var active: Bool
    """Whether a header has started a sequence that is still being read."""
    var at_start: Bool
    """Whether the next byte begins a line."""
    var pending_cr: Bool
    """Whether a carriage return at a chunk boundary needs resolution."""
    var seen: Bool
    """Whether sequence data has been seen for the active header."""
    var failed: Bool
    """Whether a previous error has stopped parsing."""
    var limit: Int
    """Maximum buffer size in bytes."""

    def __init__(
        out self,
        var reader: Self.R,
        *,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
    ) raises:
        """Take ownership of a byte source for FASTA input.

        Args:
            reader: Input stream positioned at the first byte.
            capacity: Initial input buffer size in bytes.
            max_capacity: Buffer growth limit in bytes.

        Raises:
            Error: Invalid settings or failure to initialize the input stream.
        """
        if (
            capacity <= 0
            or max_capacity < capacity
            or max_capacity > MAX_CAPACITY
        ):
            raise Error("Invalid FASTA buffer capacity")
        self.lines = LineIterator(reader^, capacity, True, max_capacity)
        self.scratch = List[Byte]()
        self.pending_cr = False
        self.number = 0
        self.active = False
        self.at_start = True
        self.seen = False
        self.failed = False
        self.limit = max_capacity

    def __init__(
        out self: FastaReader[GzipDecoder[], Self.check_ascii, Self.strict],
        path: String,
        *,
        threads: Int = 1,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
    ) raises:
        """Open a plain or gzip-compressed FASTA file.

        Args:
            path: Input filename. Compression is detected from the contents.
            threads: Decompression budget. One selects serial input.
            capacity: Initial input buffer size in bytes.
            max_capacity: Buffer growth limit in bytes.

        Raises:
            Error: Invalid settings or failure to initialize the input stream.
        """
        self = type_of(self)(
            GzipDecoder(path, threads=threads),
            capacity=capacity,
            max_capacity=max_capacity,
        )

    def __init__(
        out self: FastaReader[GzipDecoder[], Self.check_ascii, Self.strict],
        var file: FileHandle,
        *,
        threads: Int = 1,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
    ) raises:
        """Take ownership and detect plain or gzip input at the current position.
        """
        self = type_of(self)(
            GzipDecoder(file^, threads=threads),
            capacity=capacity,
            max_capacity=max_capacity,
        )

    def has_more(self) -> Bool:
        """Report whether reading may continue. Only the next read
        establishes whether another record exists.
        """
        return not self.failed and (self.active or self.lines.has_more())

    def _error(self, message: String) -> ParseError:
        return ParseError(
            message,
            self.number if self.active else self.number + 1,
            self.lines.get_line_number() + 1,
            Int64(self.lines.stream_position()),
        )

    def next_header(
        mut self,
    ) raises ParseError -> Optional[
        StringSpan[origin=ImmOrigin(type_of(Span(self.scratch)).origin)]
    ]:
        """Begin a FASTA record without assembling its sequence.

        Finish the sequence with `next_chunk()` through None, or call
        `skip_sequence()` before requesting another header. Use `next_view()`
        when the complete sequence fits in the reader’s buffer.

        Returns:
            Borrowed header text without the leading marker, or None at EOF.

        Raises:
            ParseError: The previous sequence is still active, the header
                is invalid or the source fails.

        ```mojo
        from blazeseq import FastaReader

        var reader = FastaReader("reference.fa")
        while case .some(header) = reader.next_header():
            print(header)
            reader.skip_sequence()
        ```
        """
        if self.failed:
            raise self._error("Input previously failed")
        if self.active:
            raise self._error(
                "Finish the current sequence or call skip_sequence()"
            )
        self.failed = True
        while True:
            var ctx = ParseContext(
                self.number + 1,
                self.lines.get_line_number() + 1,
                Int64(self.lines.stream_position()),
            )
            try:
                var data = self.lines.read_line()
                if not data:
                    self.failed = False
                    return None
                var line = _strip_spaces(data.take())
                if not len(line):
                    continue
                if line[0] != 62:
                    raise Error(
                        "FASTA: sequence id line does not start with '>'"
                    )
                var header = _strip_spaces(line[1:])
                comptime if Self.strict:
                    if not len(header) or line[1] <= 32:
                        raise Error("Missing FASTA identifier")
                comptime if Self.check_ascii or Self.strict:
                    if _check_ascii(header) != FastxErrorCode.OK:
                        raise Error("Non ASCII letters found")
                self.scratch.clear()
                self.scratch.extend(header)
                self.active = True
                self.at_start = True
                self.seen = False
                self.number += 1
                self.failed = False
                return StringSpan(unsafe_from_utf8=Span(self.scratch))
            except err:
                raise field_error(ctx, String(err))

    def _indented_header(mut self) raises -> Bool:
        """Look past indentation without consuming any sequence bytes."""
        var i = 1
        while True:
            var raw = self.lines.buffer.view()
            while i < len(raw):
                if raw[i] == 10 or not is_posix_space(raw[i]):
                    return raw[i] == 62
                i += 1
            if self.lines.buffer.is_eof():
                return False
            if i == self.lines.buffer.capacity():
                if i == self.limit:
                    raise Error("FASTA indentation exceeds max_capacity")
                self.lines.buffer.grow_buffer(i, self.limit)
            _ = self.lines.buffer.compact_and_fill()

    def next_chunk(
        mut self,
    ) raises ParseError -> Optional[type_of(self.lines.buffer.view())]:
        """Borrow the next part of the current FASTA sequence.

        Call `next_header()` first. A line ending or a buffer boundary may
        split the sequence. Consume the bytes before advancing the reader.

        Returns:
            Sequence bytes without line endings. None ends this sequence.
            Call `next_header()` to tell whether another record follows.

        Raises:
            ParseError: No sequence is active, the input fails or sequence
                validation fails.
        """
        return self._next_chunk(self.limit)

    def _next_chunk(
        mut self, remaining: Int
    ) raises ParseError -> Optional[type_of(self.lines.buffer.view())]:
        if self.failed:
            raise self._error("Input previously failed")
        if not self.active:
            raise self._error(
                "Call next_header() before reading sequence chunks"
            )
        self.failed = True
        while True:
            if not len(self.lines.buffer) and not self.lines.buffer.is_eof():
                try:
                    _ = self.lines.buffer.compact_and_fill()
                except err:
                    raise self._error(String(err))
            var raw = self.lines.buffer.view()
            if self.pending_cr:
                self.pending_cr = False
                if not len(raw) or raw[0] != 10:
                    comptime if Self.strict:
                        raise self._error(
                            "Unexpected carriage return in FASTA sequence"
                        )
                    else:
                        if not remaining:
                            raise self._capacity_error()
                        self.seen = True
                        self.failed = False
                        # The literal outlives every possible buffer borrow.
                        comptime O = type_of(self.lines.buffer.view()).origin
                        return Span[Byte, O](
                            unsafe_ptr="\r".as_bytes()
                            .unsafe_ptr()
                            .unsafe_origin_cast[O](),
                            length=1,
                        )
            var done = not len(raw) or (self.at_start and raw[0] == 62)
            if (
                not done
                and self.at_start
                and raw[0] != 10
                and is_posix_space(raw[0])
            ):
                try:
                    done = self._indented_header()
                except err:
                    raise self._error(String(err))
                raw = self.lines.buffer.view()
            if done:
                if not self.seen:
                    raise self._error("FASTA record has empty sequence")
                self.active = False
                self.failed = False
                return None
            var lf = memchr(haystack=raw, chr=10)
            var n = lf if lf >= 0 else len(raw)
            var end = n
            if end and raw[end - 1] == 13:
                self.pending_cr = lf < 0
                end -= 1
            comptime if Self.check_ascii or Self.strict:
                if _check_ascii(raw[:end]) != FastxErrorCode.OK:
                    raise self._error("Non ASCII letters found")
            comptime if Self.strict:
                for b in raw[:end]:
                    if b <= 32 or b == 127:
                        raise self._error(
                            "Invalid whitespace or control byte in FASTA"
                            " sequence"
                        )
            if end > remaining:
                raise self._capacity_error()
            self.at_start = lf >= 0
            if self.at_start:
                self.lines._current_line_number += 1
            var chunk = self.lines.buffer.take(n + Int(self.at_start))[:end]
            if len(chunk):
                self.seen = True
                self.failed = False
                return chunk

    def _capacity_error(self) -> ParseError:
        return self._error(
            "FASTA sequence exceeds max_capacity. Use next_chunk() for"
            " streaming"
        )

    def skip_sequence(mut self) raises ParseError:
        """Consume unread sequence bytes without storing them."""
        while self.next_chunk():
            pass

    def next_view(
        mut self,
    ) raises ParseError -> Optional[
        FastaView[ImmOrigin(type_of(Span(self.scratch)).origin)]
    ]:
        """Assemble a header and its sequence in reusable storage. Returns
        None at EOF. Copy with to_record() before advancing. For large
        sequences use next_header() and next_chunk().
        """
        if not self.next_header():
            return None
        var split = len(self.scratch)
        while case .some(chunk) = self._next_chunk(
            self.limit - (len(self.scratch) - split)
        ):
            self.scratch.extend(chunk)
        var raw = Span(self.scratch)
        return FastaView(
            StringSpan(unsafe_from_utf8=raw[:split]),
            StringSpan(unsafe_from_utf8=raw[split:]),
        )

    def next_record(mut self) raises ParseError -> Optional[FastaRecord]:
        """Copy the next row into an independent record. Return None at EOF
        and propagate parsing errors.
        """
        if case .some(row) = self.next_view():
            return row.to_record()
        return None

    def read_into(mut self, mut record: FastaRecord) raises ParseError -> Bool:
        """Replace the supplied record, reusing its storage. Return False at
        EOF. Parse errors propagate to the caller.
        """
        if case .some(row) = self.next_view():
            row.replace(record)
            return True
        return False

    def views(
        mut self,
    ) -> _FastaViews[Self.R, Self.check_ascii, Self.strict, origin_of(self)]:
        """Iterate over borrowed rows. Consume each before advancing. Use
        next_view() for explicit error handling.
        """
        return _FastaViews(Pointer(to=self))

    def records(
        mut self,
    ) -> _FastaRecords[Self.R, Self.check_ascii, Self.strict, origin_of(self)]:
        """Iterate over owned records that survive the next read. Use
        next_record() to propagate errors.
        """
        return _FastaRecords(Pointer(to=self))


@fieldwise_init
struct _FastaViews[R: Readable, check_ascii: Bool, strict: Bool, o: MutOrigin](
    Movable
):
    var src: Pointer[FastaReader[Self.R, Self.check_ascii, Self.strict], Self.o]

    def __iter__(var self) -> Self:
        """Continue from the current reader position."""
        return self^

    @inline(.always)
    def __next__(
        mut self,
    ) raises StopIteration -> FastaView[
        ImmOrigin(type_of(Span(self.src[].scratch)).origin)
    ]:
        """Return the next borrowed view or stop after EOF or a diagnostic.
        Use next_view() to propagate errors.
        """
        try:
            var data = self.src[].next_view()
            if data:
                return data.take()
        except err:
            _report_diagnostic(err)
        raise StopIteration()


@fieldwise_init
struct _FastaRecords[
    R: Readable, check_ascii: Bool, strict: Bool, o: MutOrigin
](Movable):
    var src: Pointer[FastaReader[Self.R, Self.check_ascii, Self.strict], Self.o]

    def __iter__(var self) -> Self:
        """Continue from the current reader position."""
        return self^

    @inline(.always)
    def __next__(mut self) raises StopIteration -> FastaRecord:
        """Return the next owned record or stop after EOF or a diagnostic.
        Use next_record() to propagate errors.
        """
        try:
            var data = self.src[].next_record()
            if data:
                return data.take()
        except err:
            _report_diagnostic(err)
        raise StopIteration()
