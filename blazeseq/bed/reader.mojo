from blazeseq.errors import ParseContext, ParseError, _report_diagnostic
from blazeseq.io.fields import field_error
from blazeseq.io.delimited import DelimitedReader, LineAction, LinePolicy
from blazeseq.io.readers import Reader, FileReader
from blazeseq.io.compression import GzipReader
from blazeseq.CONSTS import DEFAULT_CAPACITY, MAX_CAPACITY
from blazeseq.bed.record import BedView, BedRecord
from std.collections.string import StringSpan


@fieldwise_init
struct BedLinePolicy(LinePolicy, Movable):
    def classify(
        mut self, line: Span[Byte, _], ctx: ParseContext
    ) raises -> LineAction:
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
    R: Reader = GzipReader[FileReader],
    flexible: Bool = False,
    strict: Bool = False,
](Movable):
    """Checked optional reads or diagnostic-only iteration over Bed rows."""

    var _rows: DelimitedReader[Self.R, BedLinePolicy, 32, Self.flexible, True]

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
        comptime assert (
            3 <= Self.standard_fields <= 9 or Self.standard_fields == 12
        ), "BED supports 3 through 9 or 12 standard fields"

    def __init__(
        out self: BedReader[
            Self.standard_fields,
            GzipReader[FileReader],
            Self.flexible,
            Self.strict,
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
        return self._rows.has_more()

    def next_view(
        mut self,
    ) raises ParseError -> Optional[
        BedView[
            type_of(self._rows.lines.buffer.view()).origin, Self.standard_fields
        ]
    ]:
        """Borrow the next row until the reader advances. Return None at clean EOF.

        Raises:
            ParseError: The input cannot be read or parsed.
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

    def read_into(mut self, mut record: BedRecord) raises ParseError -> Bool:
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

    def views(
        mut self,
    ) -> _BedViews[
        Self.standard_fields,
        Self.R,
        Self.flexible,
        Self.strict,
        origin_of(self),
    ]:
        """Iterate borrowed rows. A fetch error prints a diagnostic and stops iteration.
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
        """Iterate owned records. Use next_record() to propagate errors.
        """
        return _BedRecords(Pointer(to=self))


@fieldwise_init
struct _BedViews[
    standard_fields: Int, R: Reader, flexible: Bool, strict: Bool, o: MutOrigin
](Movable):
    var src: Pointer[
        BedReader[Self.standard_fields, Self.R, Self.flexible, Self.strict],
        Self.o,
    ]

    def __iter__(var self) -> Self:
        return self^

    @inline(.always)
    def __next__(
        mut self,
    ) raises StopIteration -> BedView[
        type_of(self.src[]._rows.lines.buffer.view()).origin,
        Self.standard_fields,
    ]:
        try:
            var data = self.src[].next_view()
            if data:
                return data.take()
        except err:
            _report_diagnostic(err)
        raise StopIteration()


@fieldwise_init
struct _BedRecords[
    standard_fields: Int, R: Reader, flexible: Bool, strict: Bool, o: MutOrigin
](Movable):
    var src: Pointer[
        BedReader[Self.standard_fields, Self.R, Self.flexible, Self.strict],
        Self.o,
    ]

    def __iter__(var self) -> Self:
        return self^

    @inline(.always)
    def __next__(mut self) raises StopIteration -> BedRecord:
        try:
            var data = self.src[].next_record()
            if data:
                return data.take()
        except err:
            _report_diagnostic(err)
        raise StopIteration()
