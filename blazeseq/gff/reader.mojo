from std.collections import Set
from blazeseq.errors import ParseContext, ParseError, _report_diagnostic
from blazeseq.io.fields import field_error, unsigned
from blazeseq.io.delimited import DelimitedReader, LineAction, LinePolicy
from blazeseq.io.readers import Readable
from blazeseq.io.compression import GzipDecoder
from blazeseq.CONSTS import DEFAULT_CAPACITY, MAX_CAPACITY
from blazeseq.gff.record import Gff3Record, Gff3View
from std.collections.string import StringSpan

from blazeseq.features import Interval, Region
from blazeseq.features.attributes import decode


struct Gff3LinePolicy[strict: Bool](LinePolicy, Movable):
    """Interpret GFF3 directives while scanning tabular features."""

    var regions: List[Region]
    """Sequence regions collected from directives so far."""
    var seen_version: Bool
    """Whether the version directive has been encountered."""
    var region_ids: Set[String]
    """Sequence identifiers already declared by region directives."""

    def __init__(out self):
        """Start with no directives or declared sequence regions."""
        self.regions = List[Region]()
        self.seen_version = False
        self.region_ids = Set[String]()

    def classify(
        mut self, line: Span[Byte, _], ctx: ParseContext
    ) raises -> LineAction:
        """Decide whether a line contains a feature, metadata or a directive
        that changes parsing.
        """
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
            var seqid = decode[False](parts[1].as_bytes(), ctx)
            comptime if Self.strict:
                var key = seqid.to_string()
                if key in self.region_ids:
                    raise Error("Duplicate GFF3 sequence-region")
                self.region_ids.add(key^)
            self.regions.append(
                Region(
                    seqid^,
                    Interval(lo - 1, _validated_end=hi),
                )
            )
        return LineAction.METADATA


struct Gff3Reader[R: Readable = GzipDecoder[], strict: Bool = False](Movable):
    """Read GFF3 features and inspect their attributes on demand.

    Sequence-region directives are collected as input advances. Read through
    EOF for a complete list.

    Views borrow the current row. A malformed field can raise ParseError
    when accessed. Use validate() to check a row and next_record() to retain
    an owned feature. Use interval() to convert inclusive feature positions
    to zero-based, half-open bounds.

    ```mojo
    from blazeseq import Gff3Reader

    var reader = Gff3Reader("genes.gff3")
    while case .some(row) = reader.next_view():
        if case .some(id) = row.attributes().get("ID"):
            print(id, row.interval().length())
    ```
    """

    var _rows: DelimitedReader[Self.R, Gff3LinePolicy[Self.strict], 9]

    def __init__(
        out self,
        var reader: Self.R,
        *,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
    ) raises:
        """Take ownership of a byte source for GFF3 input.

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
        out self: Gff3Reader[GzipDecoder[], Self.strict],
        path: String,
        *,
        threads: Int = 1,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
    ) raises:
        """Open a plain or gzip-compressed GFF3 file.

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
        out self: Gff3Reader[GzipDecoder[], Self.strict],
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
        Gff3View[type_of(self._rows.lines.buffer.view()).origin]
    ]:
        """Borrow the next row until the reader advances. Return None at EOF
        and raise ParseError on a read or parsing failure. Use
        next_record() to keep the data.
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

    def read_into(mut self, mut record: Gff3Record) raises ParseError -> Bool:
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

    def sequence_regions(ref self) -> List[Region]:
        """Copy sequence regions from directives encountered so far.

        A snapshot taken before the first read can be empty. It stays unchanged
        as more directives are encountered. For a temporary lookup, use
        `sequence_regions_ref()` between reads.

        ```mojo
        from blazeseq import Gff3Reader

        var reader = Gff3Reader("features.gff3")
        var before = reader.sequence_regions()
        while case .some(row) = reader.next_view():
            print(row.seqid())
        print(len(before), len(reader.sequence_regions_ref()))
        ```
        """
        return self._rows.policy.regions.copy()

    def sequence_regions_ref(
        ref self,
    ) -> ref[self._rows.policy.regions] List[Region]:
        """Borrow directives seen so far. End the borrow before advancing the
        reader and query again for newly encountered regions.
        """
        return self._rows.policy.regions

    def views(mut self) -> _Gff3Views[Self.R, Self.strict, origin_of(self)]:
        """Iterate over borrowed rows. Consume each before advancing. Use
        next_view() for explicit error handling.
        """
        return _Gff3Views(Pointer(to=self))

    def records(mut self) -> _Gff3Records[Self.R, Self.strict, origin_of(self)]:
        """Iterate over owned records that survive the next read. Use
        next_record() to propagate errors.
        """
        return _Gff3Records(Pointer(to=self))


@fieldwise_init
struct _Gff3Views[R: Readable, strict: Bool, o: MutOrigin](Movable):
    var src: Pointer[Gff3Reader[Self.R, Self.strict], Self.o]

    def __iter__(var self) -> Self:
        """Continue from the current reader position."""
        return self^

    @inline(.always)
    def __next__(
        mut self,
    ) raises StopIteration -> Gff3View[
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
struct _Gff3Records[R: Readable, strict: Bool, o: MutOrigin](Movable):
    var src: Pointer[Gff3Reader[Self.R, Self.strict], Self.o]

    def __iter__(var self) -> Self:
        """Continue from the current reader position."""
        return self^

    @inline(.always)
    def __next__(mut self) raises StopIteration -> Gff3Record:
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
