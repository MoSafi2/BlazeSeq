from blazeseq.errors import ParseContext, ParseError, _report_diagnostic
from blazeseq.io.fields import field_error
from blazeseq.io.delimited import DelimitedReader, LineAction, LinePolicy
from blazeseq.io.readers import Readable
from blazeseq.io.compression import GzipDecoder
from blazeseq.CONSTS import DEFAULT_CAPACITY, MAX_CAPACITY
from blazeseq.bed.record import BedView, BedRecord
from std.collections.string import StringSpan


@fieldwise_init
struct BedLinePolicy(LinePolicy, Movable):
    """Identify BED data lines, comments and browser directives."""

    def classify(
        mut self, line: Span[Byte, _], ctx: ParseContext
    ) raises -> LineAction:
        """Skip blank, comment and recognized directive lines. Data lines still
        need field parsing and validation.
        """
        if not len(line) or line[0] == 35:
            return LineAction.SKIP
        if line[0] == 32 or line[0] == 9:
            if not StringSpan(unsafe_from_utf8=line).strip().byte_length():
                return LineAction.SKIP
        if line[0] == 116 or line[0] == 98:
            var s = StringSpan(unsafe_from_utf8=line)
            if (
                s.startswith("track ")
                or s.startswith("browser ")
                or s.startswith("track\t")
                or s.startswith("browser\t")
            ):
                var i = 5 if line[0] == 116 else 7
                while i < len(line) and (line[i] == 32 or line[i] == 9):
                    i += 1
                var j = i
                while j < len(line) and line[j] != 32 and line[j] != 9:
                    j += 1
                var token = StringSpan(unsafe_from_utf8=line[i:j])
                if line[0] == 116:
                    if token.find("=").or_else(-1) > 0:
                        return LineAction.SKIP
                elif (
                    token == "position"
                    or token == "hide"
                    or token == "dense"
                    or token == "pack"
                    or token == "squish"
                    or token == "full"
                    or token == "visibility"
                ):
                    return LineAction.SKIP
        return LineAction.YIELD


struct BedReader[
    standard_fields: Int = 3,
    R: Readable = GzipDecoder[],
    flexible: Bool = False,
    strict: Bool = False,
](Movable):
    """Read zero-based, half-open BED intervals from plain or gzip input.

    With three standard fields, column four is raw extra data. With four it is
    the name. With five, an invalid score can surface on field access or
    validation after `next_view()` succeeds.

    Parameters:
        standard_fields: Interpret 3 through 9 or 12 standard columns.
            Extra columns remain accessible as raw bytes.
        R: Byte source for the underlying tabular reader.
        flexible: Allow varying field counts across rows.
        strict: Enable stricter BED field checks.

    ```mojo
    from blazeseq import BedReader

    var reader = BedReader("regions.bed")
    while case .some(row) = reader.next_view():
        print(row.chrom(), row.chrom_start(), row.chrom_end())
    ```
    """

    var _rows: DelimitedReader[Self.R, BedLinePolicy, 32, Self.flexible, True]

    def __init__(
        out self,
        var reader: Self.R,
        *,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
    ) raises:
        """Take ownership of a byte reader. Set capacity and max_capacity in
        bytes to bound input buffering.
        """
        self._rows = type_of(self._rows)(
            reader^, capacity=capacity, max_capacity=max_capacity
        )
        comptime assert (
            3 <= Self.standard_fields <= 9 or Self.standard_fields == 12
        ), "BED supports 3 through 9 or 12 standard fields"

    def __init__(
        out self: BedReader[
            Self.standard_fields,
            GzipDecoder[],
            Self.flexible,
            Self.strict,
        ],
        path: String,
        *,
        threads: Int = 1,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
    ) raises:
        """Open a plain or gzip BED path. Set threads for decompression and
        capacity and max_capacity in bytes. Opening or invalid limits can
        raise.
        """
        self = type_of(self)(
            GzipDecoder(path, threads=threads),
            capacity=capacity,
            max_capacity=max_capacity,
        )

    def __init__(
        out self: BedReader[
            Self.standard_fields,
            GzipDecoder[],
            Self.flexible,
            Self.strict,
        ],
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
        """Check for possible input. Only a checked read confirms EOF."""
        return self._rows.has_more()

    def next_view(
        mut self,
    ) raises ParseError -> Optional[
        BedView[
            type_of(self._rows.lines.buffer.view()).origin, Self.standard_fields
        ]
    ]:
        """Borrow the next BED row until the reader advances.

        Returns:
            A view with lazily parsed columns, or None at clean EOF.
            Call `validate()` to check all configured fields.

        Raises:
            ParseError: Reading fails or the row lacks required columns.
        """
        if case .some(row) = self._rows.next_view():
            if len(row) < Self.standard_fields:
                self._rows.failed = True
                raise field_error(row.ctx, "BED: too few standard fields")
            return BedView[
                type_of(self._rows.lines.buffer.view()).origin,
                Self.standard_fields,
            ](row.copy(), Self.strict)
        return None

    def next_record(mut self) raises ParseError -> Optional[BedRecord]:
        """Parse and own the next row, or return None at EOF. Invalid fields
        raise ParseError before a record is returned.
        """
        if case .some(row) = self.next_view():
            try:
                return row.to_record()
            except err:
                self._rows.failed = True
                raise err^
        return None

    def read_into(mut self, mut record: BedRecord) raises ParseError -> Bool:
        """Replace record with the next parsed row. Return False at EOF. A
        malformed row raises ParseError.
        """
        if case .some(row) = self.next_view():
            try:
                row.replace(record)
                return True
            except err:
                self._rows.failed = True
                raise err^
        return False

    def views(
        mut self,
    ) -> _BedViews[
        Self.standard_fields,
        Self.R,
        Self.flexible,
        Self.strict,
        origin_of(self),
    ]:
        """Iterate borrowed rows. A read failure prints a diagnostic and ends
        iteration. Use next_view() for checked reads.
        """
        return _BedViews(Pointer(to=self))

    def records(
        mut self,
    ) -> _BedRecords[
        Self.standard_fields,
        Self.R,
        Self.flexible,
        Self.strict,
        origin_of(self),
    ]:
        """Iterate owned records. Use next_record() to catch parse errors
        instead of ending the loop with a diagnostic.
        """
        return _BedRecords(Pointer(to=self))


@fieldwise_init
struct _BedViews[
    standard_fields: Int,
    R: Readable,
    flexible: Bool,
    strict: Bool,
    o: MutOrigin,
](Movable):
    var src: Pointer[
        BedReader[Self.standard_fields, Self.R, Self.flexible, Self.strict],
        Self.o,
    ]

    def __iter__(var self) -> Self:
        """Continue from the current reader position."""
        return self^

    @inline(.always)
    def __next__(
        mut self,
    ) raises StopIteration -> BedView[
        type_of(self.src[]._rows.lines.buffer.view()).origin,
        Self.standard_fields,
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
struct _BedRecords[
    standard_fields: Int,
    R: Readable,
    flexible: Bool,
    strict: Bool,
    o: MutOrigin,
](Movable):
    var src: Pointer[
        BedReader[Self.standard_fields, Self.R, Self.flexible, Self.strict],
        Self.o,
    ]

    def __iter__(var self) -> Self:
        """Continue from the current reader position."""
        return self^

    @inline(.always)
    def __next__(mut self) raises StopIteration -> BedRecord:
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
