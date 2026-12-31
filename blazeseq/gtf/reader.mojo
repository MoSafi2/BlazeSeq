from blazeseq.errors import ParseContext, ParseError, _report_diagnostic
from blazeseq.io.fields import field_error
from blazeseq.io.delimited import DelimitedReader, LineAction, LinePolicy
from blazeseq.io.readers import Readable
from blazeseq.io.compression import GzipDecoder
from blazeseq.CONSTS import DEFAULT_CAPACITY, MAX_CAPACITY
from blazeseq.gtf.record import GtfRecord, GtfView


@fieldwise_init
struct GtfLinePolicy(LinePolicy, Movable):
    """Identify GTF feature lines and skip comments."""

    def classify(
        mut self, line: Span[Byte, _], ctx: ParseContext
    ) raises -> LineAction:
        """Skip blank lines and comments and yield other lines as data rows."""
        if not len(line) or line[0] == 35:
            return LineAction.SKIP
        return LineAction.YIELD


struct GtfReader[R: Readable = GzipDecoder[], strict: Bool = False](Movable):
    """Read GTF features and inspect their attributes on demand.

    Enable `strict_mandatory_attrs` to require gene_id and transcript_id during
    validation. Full `strict` mode also requires a frame for CDS, start_codon
    and stop_codon. A CDS with both IDs and a dot for its frame illustrates the
    difference.

    Views borrow the current row. A malformed field can raise ParseError
    when accessed. Use validate() to check a row and next_record() to retain
    an owned feature. Use interval() to convert inclusive feature positions
    to zero-based, half-open bounds.

    ```mojo
    from blazeseq import GtfReader

    var reader = GtfReader("genes.gtf")
    while case .some(row) = reader.next_view():
        if case .some(id) = row.attributes().get("gene_id"):
            print(id, row.interval().length())
    ```
    """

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
        """Take ownership of a byte source for GTF input.

        Args:
            reader: Input stream positioned at the first byte.
            capacity: Initial input buffer size in bytes.
            max_capacity: Buffer growth limit in bytes.
            strict_mandatory_attrs: Enforce mandatory attribute checks even
                when the full strict mode is disabled.

        Raises:
            Error: Invalid settings or failure to initialize the input stream.
        """
        self._rows = type_of(self._rows)(
            reader^, capacity=capacity, max_capacity=max_capacity
        )
        self._mandatory = strict_mandatory_attrs

    def __init__(
        out self: GtfReader[GzipDecoder[], Self.strict],
        path: String,
        *,
        threads: Int = 1,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
        strict_mandatory_attrs: Bool = False,
    ) raises:
        """Open a plain or gzip-compressed GTF file.

        Args:
            path: Input filename. Compression is detected from the contents.
            threads: Decompression budget. One selects serial input.
            capacity: Initial input buffer size in bytes.
            max_capacity: Buffer growth limit in bytes.
            strict_mandatory_attrs: Enforce mandatory attribute checks even
                when the full strict mode is disabled.

        Raises:
            Error: Invalid settings or failure to initialize the input stream.
        """
        self = type_of(self)(
            GzipDecoder(path, threads=threads),
            capacity=capacity,
            max_capacity=max_capacity,
            strict_mandatory_attrs=strict_mandatory_attrs,
        )

    def __init__(
        out self: GtfReader[GzipDecoder[], Self.strict],
        var file: FileHandle,
        *,
        threads: Int = 1,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
        strict_mandatory_attrs: Bool = False,
    ) raises:
        """Take ownership and detect plain or gzip input at the current position.
        """
        self = type_of(self)(
            GzipDecoder(file^, threads=threads),
            capacity=capacity,
            max_capacity=max_capacity,
            strict_mandatory_attrs=strict_mandatory_attrs,
        )

    def has_more(self) -> Bool:
        """Report whether reading may continue. Only the next read
        establishes whether another record exists.
        """
        return self._rows.has_more()

    def next_view(
        mut self,
    ) raises ParseError -> Optional[
        GtfView[type_of(self._rows.lines.buffer.view()).origin]
    ]:
        """Borrow the next row until the reader advances. Return None at EOF
        and raise ParseError on a read or parsing failure. Use
        next_record() to keep the data.
        """
        if case .some(row) = self._rows.next_view():
            if len(row) != 9:
                self._rows.failed = True
                raise field_error(row.ctx, "Expected exactly nine fields")
            return GtfView[type_of(self._rows.lines.buffer.view()).origin](
                row.copy(), Self.strict or self._mandatory, Self.strict
            )
        return None

    def next_record(mut self) raises ParseError -> Optional[GtfRecord]:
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

    def read_into(mut self, mut record: GtfRecord) raises ParseError -> Bool:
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

    def views(mut self) -> _GtfViews[Self.R, Self.strict, origin_of(self)]:
        """Iterate over borrowed rows. Consume each before advancing. Use
        next_view() for explicit error handling.
        """
        return _GtfViews(Pointer(to=self))

    def records(mut self) -> _GtfRecords[Self.R, Self.strict, origin_of(self)]:
        """Iterate over owned records that survive the next read. Use
        next_record() to propagate errors.
        """
        return _GtfRecords(Pointer(to=self))


@fieldwise_init
struct _GtfViews[R: Readable, strict: Bool, o: MutOrigin](Movable):
    var src: Pointer[GtfReader[Self.R, Self.strict], Self.o]

    def __iter__(var self) -> Self:
        """Continue from the current reader position."""
        return self^

    @inline(.always)
    def __next__(
        mut self,
    ) raises StopIteration -> GtfView[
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
struct _GtfRecords[R: Readable, strict: Bool, o: MutOrigin](Movable):
    var src: Pointer[GtfReader[Self.R, Self.strict], Self.o]

    def __iter__(var self) -> Self:
        """Continue from the current reader position."""
        return self^

    @inline(.always)
    def __next__(mut self) raises StopIteration -> GtfRecord:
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
