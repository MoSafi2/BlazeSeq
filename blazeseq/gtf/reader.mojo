from blazeseq.errors import ParseContext, ParseError, _report_diagnostic
from blazeseq.io.fields import field_error
from blazeseq.io.delimited import DelimitedReader, LineAction, LinePolicy
from blazeseq.io.readers import Reader, FileReader
from blazeseq.io.compression import GzipReader
from blazeseq.CONSTS import DEFAULT_CAPACITY, MAX_CAPACITY
from blazeseq.gtf.record import GtfRecord, GtfView


@fieldwise_init
struct GtfLinePolicy(LinePolicy, Movable):
    def classify(
        mut self, line: Span[Byte, _], ctx: ParseContext
    ) raises -> LineAction:
        if not len(line) or line[0] == 35:
            return LineAction.SKIP
        return LineAction.YIELD


struct GtfReader[R: Reader = GzipReader[FileReader], strict: Bool = False](
    Movable
):
    """Checked optional reads or diagnostic-only iteration over Gtf rows."""

    var _rows: DelimitedReader[Self.R, GtfLinePolicy, 9]
    var _mandatory: Bool

    def __init__(
        out self,
        var reader: Self.R,
        *,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
        strict_mandatory_attrs: Bool = False,
    ) raises:
        """Consume the supplied byte source. Supply decompressed bytes for an injected reader."""
        self._rows = type_of(self._rows)(
            reader^, capacity=capacity, max_capacity=max_capacity
        )
        self._mandatory = strict_mandatory_attrs

    def __init__(
        out self: GtfReader[GzipReader[FileReader], Self.strict],
        path: String,
        *,
        threads: Int = 1,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
        strict_mandatory_attrs: Bool = False,
    ) raises:
        """Open a file and detect gzip from its contents. Opening can fail before the first read."""
        self = type_of(self)(
            GzipReader[FileReader](path, threads=threads),
            capacity=capacity,
            max_capacity=max_capacity,
            strict_mandatory_attrs=strict_mandatory_attrs,
        )

    def has_more(self) -> Bool:
        """Check for remaining input. Use a checked read to distinguish clean EOF from failure."""
        return self._rows.has_more()

    def next_view(
        mut self,
    ) raises ParseError -> Optional[
        GtfView[type_of(self._rows.lines.buffer.view()).origin]
    ]:
        """Borrow the next row until the reader advances. Return None at clean EOF.

        Raises:
            ParseError: The input cannot be read or parsed.
        """
        if case .some(row) = self._rows.next_view():
            if len(row) != 9:
                self._rows.failed = True
                raise field_error(row.ctx, "Expected exactly nine fields")
            return GtfView[type_of(self._rows.lines.buffer.view()).origin](
                row.copy(), Self.strict or self._mandatory
            )
        return None

    def next_record(mut self) raises ParseError -> Optional[GtfRecord]:
        """Return an independent record or None at clean EOF.

        Raises:
            ParseError: The input cannot be read or parsed.
        """
        if case .some(row) = self.next_view():
            try:
                return row.to_record()
            except err:
                self._rows.failed = True
                raise err^
        return None

    def read_into(mut self, mut record: GtfRecord) raises ParseError -> Bool:
        """Replace the destination on success. Return False at clean EOF.

        Raises:
            ParseError: The input cannot be read or parsed.
        """
        if case .some(row) = self.next_view():
            try:
                row.replace(record)
                return True
            except err:
                self._rows.failed = True
                raise err^
        return False

    def views(mut self) -> _GtfViews[Self.R, Self.strict, origin_of(self)]:
        """Iterate borrowed rows. A fetch error prints a diagnostic and stops iteration.
        """
        return _GtfViews(Pointer(to=self))

    def records(mut self) -> _GtfRecords[Self.R, Self.strict, origin_of(self)]:
        """Iterate owned records. Use next_record() to propagate errors.
        """
        return _GtfRecords(Pointer(to=self))


@fieldwise_init
struct _GtfViews[R: Reader, strict: Bool, o: MutOrigin](Movable):
    var src: Pointer[GtfReader[Self.R, Self.strict], Self.o]

    def __iter__(var self) -> Self:
        return self^

    @inline(.always)
    def __next__(
        mut self,
    ) raises StopIteration -> GtfView[
        type_of(self.src[]._rows.lines.buffer.view()).origin
    ]:
        try:
            var data = self.src[].next_view()
            if data:
                return data.take()
        except err:
            _report_diagnostic(err)
        raise StopIteration()


@fieldwise_init
struct _GtfRecords[R: Reader, strict: Bool, o: MutOrigin](Movable):
    var src: Pointer[GtfReader[Self.R, Self.strict], Self.o]

    def __iter__(var self) -> Self:
        return self^

    @inline(.always)
    def __next__(mut self) raises StopIteration -> GtfRecord:
        try:
            var data = self.src[].next_record()
            if data:
                return data.take()
        except err:
            _report_diagnostic(err)
        raise StopIteration()
