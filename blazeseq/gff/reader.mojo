from blazeseq.errors import ParseContext, ParseError, _report_diagnostic
from blazeseq.io.fields import field_error, unsigned
from blazeseq.io.delimited import DelimitedReader, LineAction, LinePolicy
from blazeseq.io.readers import Reader, FileReader
from blazeseq.io.compression import GzipReader
from blazeseq.CONSTS import DEFAULT_CAPACITY, MAX_CAPACITY
from blazeseq.gff.record import Gff3Record, Gff3View
from std.collections.string import StringSpan

from blazeseq.gff.record import SequenceRegion
from blazeseq.features import Interval, Position
from blazeseq.features.attributes import decode


struct Gff3LinePolicy[strict: Bool](LinePolicy, Movable):
    var regions: List[SequenceRegion]
    var seen_version: Bool

    def __init__(out self):
        self.regions = List[SequenceRegion]()
        self.seen_version = False

    def classify(
        mut self, line: Span[Byte, _], ctx: ParseContext
    ) raises -> LineAction:
        if (
            Self.strict
            and ctx.line_number == 1
            and not (
                StringSpan(unsafe_from_utf8=line).startswith("##gff-version ")
                or StringSpan(unsafe_from_utf8=line).startswith(
                    "##gff-version\t"
                )
            )
        ):
            raise Error("Missing initial GFF3 version")
        if not len(line):
            return LineAction.SKIP
        if line[0] == 62:
            return LineAction.STOP
        if line[0] != 35:
            return LineAction.YIELD
        if len(line) < 2 or line[1] != 35:
            return LineAction.SKIP
        var directive = StringSpan(unsafe_from_utf8=line).strip()
        if directive == "##FASTA":
            return LineAction.STOP
        var parts = directive.split()
        if parts[0] == "##gff-version":
            if len(parts) != 2 or (
                parts[1] != "3" and not parts[1].startswith("3.")
            ):
                raise Error("Expected GFF version 3.x")
            if Self.strict and self.seen_version:
                raise Error("Duplicate GFF version")
            for part in parts[1].split("."):
                _ = unsigned(part.as_bytes(), ctx)
            self.seen_version = True
        elif parts[0] == "##sequence-region":
            if len(parts) != 4:
                raise Error("Invalid GFF3 sequence-region")
            var lo = unsigned(parts[2].as_bytes(), ctx)
            var hi = unsigned(parts[3].as_bytes(), ctx)
            if lo == 0 or lo > hi:
                raise Error("Invalid GFF3 sequence-region bounds")
            self.regions.append(
                SequenceRegion(
                    decode[False](parts[1].as_bytes(), ctx),
                    Interval(Position(lo, True), Position(hi, True), True),
                )
            )
        return LineAction.METADATA


struct Gff3Reader[R: Reader = GzipReader[FileReader], strict: Bool = False](
    Movable
):
    """Checked optional reads or diagnostic-only iteration over Gff3 rows."""

    var _rows: DelimitedReader[Self.R, Gff3LinePolicy[Self.strict], 9]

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
        out self: Gff3Reader[GzipReader[FileReader], Self.strict],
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
        Gff3View[type_of(self._rows.lines.buffer.view()).origin]
    ]:
        """Borrow the next row until the reader advances. Return None at clean EOF.

        Raises:
            ParseError: The input cannot be read or parsed.
        """
        if case .some(row) = self._rows.next_view():
            if len(row) != 9:
                self._rows.failed = True
                raise field_error(row.ctx, "Expected exactly nine fields")
            return Gff3View[type_of(self._rows.lines.buffer.view()).origin](
                row.copy(), Self.strict
            )
        if Self.strict and not self._rows.policy.seen_version:
            self._rows.failed = True
            raise ParseError("Missing initial GFF3 version", 1, 1, 0)
        return None

    def next_record(mut self) raises ParseError -> Optional[Gff3Record]:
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

    def read_into(mut self, mut record: Gff3Record) raises ParseError -> Bool:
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

    def sequence_regions(ref self) -> List[SequenceRegion]:
        """Copy the sequence-region directives encountered so far."""
        return self._rows.policy.regions.copy()

    def sequence_regions_ref(
        ref self,
    ) -> ref[self._rows.policy.regions] List[SequenceRegion]:
        """Borrow the current region list. Finish using it before advancing."""
        return self._rows.policy.regions

    def views(mut self) -> _Gff3Views[Self.R, Self.strict, origin_of(self)]:
        """Iterate borrowed rows. A fetch error prints a diagnostic and stops iteration.
        """
        return _Gff3Views(Pointer(to=self))

    def records(mut self) -> _Gff3Records[Self.R, Self.strict, origin_of(self)]:
        """Iterate owned records. Use next_record() to propagate errors.
        """
        return _Gff3Records(Pointer(to=self))


@fieldwise_init
struct _Gff3Views[R: Reader, strict: Bool, o: MutOrigin](Movable):
    var src: Pointer[Gff3Reader[Self.R, Self.strict], Self.o]

    def __iter__(var self) -> Self:
        return self^

    @inline(.always)
    def __next__(
        mut self,
    ) raises StopIteration -> Gff3View[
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
struct _Gff3Records[R: Reader, strict: Bool, o: MutOrigin](Movable):
    var src: Pointer[Gff3Reader[Self.R, Self.strict], Self.o]

    def __iter__(var self) -> Self:
        return self^

    @inline(.always)
    def __next__(mut self) raises StopIteration -> Gff3Record:
        try:
            var data = self.src[].next_record()
            if data:
                return data.take()
        except err:
            _report_diagnostic(err)
        raise StopIteration()
