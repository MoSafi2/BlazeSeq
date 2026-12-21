from blazeseq.errors import ParseError, _report_diagnostic
from blazeseq.io.fields import field_error
from blazeseq.io.delimited import DelimitedReader, DefaultLinePolicy
from blazeseq.io.readers import Reader, FileReader
from blazeseq.io.compression import GzipReader
from blazeseq.CONSTS import DEFAULT_CAPACITY, MAX_CAPACITY
from blazeseq.fai.record import FaiView, FaiRecord


struct FaiReader[R: Reader = GzipReader[FileReader], strict: Bool = False](
    Movable
):
    """Checked optional reads or diagnostic-only iteration over Fai rows."""

    var _rows: DelimitedReader[Self.R, DefaultLinePolicy, 6]

    def __init__(
        out self,
        var reader: Self.R,
        *,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
    ) raises:
        """Consume the supplied byte source. Supply decompressed bytes for an injected reader."""
        self._rows = type_of(self._rows)(
            reader^, capacity=capacity, max_capacity=max_capacity
        )

    def __init__(
        out self: FaiReader[GzipReader[FileReader], Self.strict],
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
        return self._rows.has_more()

    def next_view(
        mut self,
    ) raises ParseError -> Optional[
        FaiView[type_of(self._rows.lines.buffer.view()).origin]
    ]:
        """Borrow the next row until the reader advances. Return None at clean EOF.

        Raises:
            ParseError: The input cannot be read or parsed.
        """
        if case .some(row) = self._rows.next_view():
            if len(row) != 5 and len(row) != 6:
                self._rows.failed = True
                raise field_error(row.ctx, "FAI requires five or six fields")
            return FaiView[type_of(self._rows.lines.buffer.view()).origin](
                row.copy(), Self.strict
            )
        return None

    def next_record(mut self) raises ParseError -> Optional[FaiRecord]:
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

    def read_into(mut self, mut record: FaiRecord) raises ParseError -> Bool:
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

    def collect(mut self) raises ParseError -> List[FaiRecord]:
        """Consume the remaining index into owned entries. Memory grows with the number of sequences."""
        var out = List[FaiRecord]()
        while True:
            var item = self.next_record()
            if not item:
                return out^
            out.append(item.take())

    def views(mut self) -> _FaiViews[Self.R, Self.strict, origin_of(self)]:
        """Iterate borrowed rows. A fetch error prints a diagnostic and stops iteration.
        """
        return _FaiViews(Pointer(to=self))

    def records(mut self) -> _FaiRecords[Self.R, Self.strict, origin_of(self)]:
        """Iterate owned records. Use next_record() to propagate errors.
        """
        return _FaiRecords(Pointer(to=self))


@fieldwise_init
struct _FaiViews[R: Reader, strict: Bool, o: MutOrigin](Movable):
    var src: Pointer[FaiReader[Self.R, Self.strict], Self.o]

    def __iter__(var self) -> Self:
        return self^

    @inline(.always)
    def __next__(
        mut self,
    ) raises StopIteration -> FaiView[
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
struct _FaiRecords[R: Reader, strict: Bool, o: MutOrigin](Movable):
    var src: Pointer[FaiReader[Self.R, Self.strict], Self.o]

    def __iter__(var self) -> Self:
        return self^

    @inline(.always)
    def __next__(mut self) raises StopIteration -> FaiRecord:
        try:
            var data = self.src[].next_record()
            if data:
                return data.take()
        except err:
            _report_diagnostic(err)
        raise StopIteration()
