from blazeseq.errors import ParseError, _report_diagnostic
from blazeseq.io.fields import field_error
from blazeseq.io.delimited import DelimitedReader, DefaultLinePolicy
from blazeseq.io.readers import Readable
from blazeseq.io.compression import GzipDecoder
from blazeseq.CONSTS import DEFAULT_CAPACITY, MAX_CAPACITY
from blazeseq.fai.record import FaiView, FaiRecord


struct FaiReader[R: Readable = GzipDecoder[], strict: Bool = False](Movable):
    """Read a FASTA or FASTQ index one entry at a time.

    Use collect() for an owned list of the remaining entries. A line’s width
    counts its terminator, while line_bases() counts only sequence bases.

    ```mojo
    from blazeseq import FaiReader

    var reader = FaiReader("reference.fa.fai")
    while case .some(entry) = reader.next_view():
        print(entry.name(), entry.length(), entry.line_width())
    ```
    """

    var _rows: DelimitedReader[Self.R, DefaultLinePolicy, 6]

    def __init__(
        out self,
        var reader: Self.R,
        *,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
    ) raises:
        """Take ownership of a byte source for FAI input.

        Args:
            reader: Input stream positioned at the first byte.
            capacity: Initial input buffer size in bytes.
            max_capacity: Buffer growth limit in bytes.

        Raises:
            Error: Invalid settings or failure to initialize the input stream.
        """
        self._rows = type_of(self._rows)(
            reader^, capacity=capacity, max_capacity=max_capacity
        )

    def __init__(
        out self: FaiReader[GzipDecoder[], Self.strict],
        path: String,
        *,
        threads: Int = 1,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
    ) raises:
        """Open a plain or gzip-compressed FAI file.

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
        out self: FaiReader[GzipDecoder[], Self.strict],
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
        return self._rows.has_more()

    def next_view(
        mut self,
    ) raises ParseError -> Optional[
        FaiView[type_of(self._rows.lines.buffer.view()).origin]
    ]:
        """Borrow the next row until the reader advances. Return None at EOF
        and raise ParseError on a read or parsing failure. Use
        next_record() to keep the data.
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
        """Copy the next row into an independent record. Return None at EOF
        and propagate parsing errors.
        """
        if case .some(row) = self.next_view():
            try:
                return row.to_record()
            except err:
                self._rows.failed = True
                raise err^
        return None

    def read_into(mut self, mut record: FaiRecord) raises ParseError -> Bool:
        """Replace the supplied record, reusing its storage. Return False at
        EOF. Parse errors propagate to the caller.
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
        """Read the remaining index entries into an owned list in file order.
        Parsing stops at the first error.
        """
        var out = List[FaiRecord]()
        while True:
            var item = self.next_record()
            if not item:
                return out^
            out.append(item.take())

    def views(mut self) -> _FaiViews[Self.R, Self.strict, origin_of(self)]:
        """Iterate over borrowed rows. Consume each before advancing. Use
        next_view() for explicit error handling.
        """
        return _FaiViews(Pointer(to=self))

    def records(mut self) -> _FaiRecords[Self.R, Self.strict, origin_of(self)]:
        """Iterate over owned records that survive the next read. Use
        next_record() to propagate errors.
        """
        return _FaiRecords(Pointer(to=self))


@fieldwise_init
struct _FaiViews[R: Readable, strict: Bool, o: MutOrigin](Movable):
    var src: Pointer[FaiReader[Self.R, Self.strict], Self.o]

    def __iter__(var self) -> Self:
        """Continue from the current reader position."""
        return self^

    @inline(.always)
    def __next__(
        mut self,
    ) raises StopIteration -> FaiView[
        type_of(self.src[]._rows.lines.buffer.view()).origin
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
struct _FaiRecords[R: Readable, strict: Bool, o: MutOrigin](Movable):
    var src: Pointer[FaiReader[Self.R, Self.strict], Self.o]

    def __iter__(var self) -> Self:
        """Continue from the current reader position."""
        return self^

    @inline(.always)
    def __next__(mut self) raises StopIteration -> FaiRecord:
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
