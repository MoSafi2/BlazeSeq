from blazeseq.errors import ParseContext, ParseError, _report_diagnostic
from blazeseq.io.fields import field_error
from blazeseq.io.readers import Reader, FileReader
from blazeseq.io.compression import GzipReader
from blazeseq.CONSTS import DEFAULT_CAPACITY, MAX_CAPACITY

from blazeseq.errors import FastxErrorCode
from blazeseq.utils import _check_ascii, _strip_spaces, memchr
from blazeseq.fasta.record import FastaRecord, FastaView
from blazeseq.io.buffered import LineIterator
from std.collections.string import StringSpan


struct FastaReader[
    R: Reader = GzipReader[FileReader],
    check_ascii: Bool = False,
    strict: Bool = False,
](Movable):
    """Read contiguous sequences or consume the current sequence one chunk at a time.
    """

    var lines: LineIterator[Self.R]
    var scratch: List[Byte]
    var number: Int
    var active: Bool
    var at_start: Bool
    var pending_cr: Bool
    var seen: Bool
    var failed: Bool
    var limit: Int

    def __init__(
        out self,
        var reader: Self.R,
        *,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
    ) raises:
        """Consume the supplied byte source. Supply decompressed bytes for an injected reader."""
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
        out self: FastaReader[
            GzipReader[FileReader], Self.check_ascii, Self.strict
        ],
        path: String,
        *,
        threads: Int = 1,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
    ) raises:
        """Open a file and detect gzip from its contents. Opening can fail before the first read."""
        self = type_of(self)(
            GzipReader[FileReader](path, threads=threads),
            capacity=capacity,
            max_capacity=max_capacity,
        )

    def has_more(self) -> Bool:
        """Check for remaining input. Use a checked read to distinguish clean EOF from failure."""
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
        """Begin a record. Consume chunks through None or call skip_sequence."""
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

    def next_chunk(
        mut self,
    ) raises ParseError -> Optional[type_of(self.lines.buffer.view())]:
        """Borrow sequence bytes up to the next line ending or buffer boundary.
        """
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
            if not len(raw) or (self.at_start and raw[0] == 62):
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
            self.at_start = lf >= 0
            if self.at_start:
                self.lines._current_line_number += 1
            var chunk = self.lines.buffer.take(n + Int(self.at_start))[:end]
            if len(chunk):
                self.seen = True
                self.failed = False
                return chunk

    def skip_sequence(mut self) raises ParseError:
        """Consume unread sequence bytes without storing them."""
        while self.next_chunk():
            pass

    def next_view(
        mut self,
    ) raises ParseError -> Optional[
        FastaView[ImmOrigin(type_of(Span(self.scratch)).origin)]
    ]:
        """Borrow the next row until the reader advances. Return None at clean EOF.

        Raises:
            ParseError: The input cannot be read or parsed.
        """
        if not self.next_header():
            return None
        var split = len(self.scratch)
        while case .some(chunk) = self.next_chunk():
            if len(chunk) > self.limit - (len(self.scratch) - split):
                self.failed = True
                raise self._error(
                    "FASTA sequence exceeds max_capacity. Use next_chunk() for"
                    " streaming"
                )
            self.scratch.extend(chunk)
        var raw = Span(self.scratch)
        return FastaView(
            StringSpan(unsafe_from_utf8=raw[:split]),
            StringSpan(unsafe_from_utf8=raw[split:]),
        )

    def next_record(mut self) raises ParseError -> Optional[FastaRecord]:
        """Return an independent record or None at clean EOF.

        Raises:
            ParseError: The input cannot be read or parsed.
        """
        if case .some(row) = self.next_view():
            return row.to_record()
        return None

    def read_into(mut self, mut record: FastaRecord) raises ParseError -> Bool:
        """Replace the destination on success. Return False at clean EOF.

        Raises:
            ParseError: The input cannot be read or parsed.
        """
        if case .some(row) = self.next_view():
            row.replace(record)
            return True
        return False

    def views(
        mut self,
    ) -> _FastaViews[Self.R, Self.check_ascii, Self.strict, origin_of(self)]:
        """Iterate borrowed rows. A fetch error prints a diagnostic and stops iteration.
        """
        return _FastaViews(Pointer(to=self))

    def records(
        mut self,
    ) -> _FastaRecords[Self.R, Self.check_ascii, Self.strict, origin_of(self)]:
        """Iterate owned records. Use next_record() to propagate errors.
        """
        return _FastaRecords(Pointer(to=self))


@fieldwise_init
struct _FastaViews[R: Reader, check_ascii: Bool, strict: Bool, o: MutOrigin](
    Movable
):
    var src: Pointer[FastaReader[Self.R, Self.check_ascii, Self.strict], Self.o]

    def __iter__(var self) -> Self:
        return self^

    @inline(.always)
    def __next__(
        mut self,
    ) raises StopIteration -> FastaView[
        ImmOrigin(type_of(Span(self.src[].scratch)).origin)
    ]:
        try:
            var data = self.src[].next_view()
            if data:
                return data.take()
        except err:
            _report_diagnostic(err)
        raise StopIteration()


@fieldwise_init
struct _FastaRecords[R: Reader, check_ascii: Bool, strict: Bool, o: MutOrigin](
    Movable
):
    var src: Pointer[FastaReader[Self.R, Self.check_ascii, Self.strict], Self.o]

    def __iter__(var self) -> Self:
        return self^

    @inline(.always)
    def __next__(mut self) raises StopIteration -> FastaRecord:
        try:
            var data = self.src[].next_record()
            if data:
                return data.take()
        except err:
            _report_diagnostic(err)
        raise StopIteration()
