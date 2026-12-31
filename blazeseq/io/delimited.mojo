from blazeseq.errors import _report_diagnostic
from std.collections import List
from std.collections.string import String, StringSpan
from std.collections import Array

from blazeseq.byte_string import BString
from blazeseq.CONSTS import DEFAULT_CAPACITY, MAX_CAPACITY
from blazeseq.io.fields import field_error
from blazeseq.io.compression import GzipDecoder
from blazeseq.io.buffered import LineIterator
from blazeseq.io.readers import Readable
from std.memory import pack_bits, unsafe_memcpy
from std.bit import count_trailing_zeros
from blazeseq.CONSTS import simd_width
from blazeseq.errors import ParseContext, ParseError


# ---------------------------------------------------------------------------
# FieldOffsets — stack-allocated field boundary table
# ---------------------------------------------------------------------------


trait LinePolicy(
    Deinitable,
    Movable,
):
    """Classify a raw line before it reaches the data-row path.

    The DelimitedReader calls `classify()` on every line. The returned
    `LineAction` controls what happens next:

      YIELD    — hand the line to the field-splitting path as a normal row.
      SKIP     — discard the line and advance.
      METADATA — policy consumed a directive, advance.
      HEADER   — parse the line as column names then advance.
      STOP     — terminate iteration immediately (e.g. embedded FASTA block).
    """

    def __init__(out self):
        """Initialize classification state before the first line."""
        ...

    @inline(.always)
    def classify(
        mut self, line: Span[UInt8, _], ctx: ParseContext
    ) raises -> LineAction:
        """Decide how the reader should handle the current line before
        splitting it into fields.
        """
        ...


@fieldwise_init
struct LineAction(
    Copyable, Equatable, Movable, TrivialRegisterPassable, Writable
):
    """The action a LinePolicy returns for a given line."""

    var _tag: UInt8

    comptime YIELD = Self(0)  # pass to caller as a data row
    """Parse the line as a data row."""
    comptime SKIP = Self(1)  # discard silently
    """Ignore the line and continue scanning."""
    comptime METADATA = Self(2)  # structured content; consumed by the policy
    """Treat the line as metadata outside the data rows."""
    comptime HEADER = Self(3)  # column-name line; parse field names from it
    """Treat the line as a header."""
    comptime STOP = Self(4)  # terminate iteration (e.g. ##FASTA in GFF3)
    """End tabular input at this line."""

    def __eq__(self, other: Self) -> Bool:
        """Compare the classification of two lines."""
        return self._tag == other._tag


@fieldwise_init
struct DefaultLinePolicy(
    Copyable, LinePolicy, Movable, TrivialRegisterPassable
):
    """The default line policy for delimited readers.

    Skips blank lines (SKIP) and yields all non-empty lines (YIELD).
    """

    @inline(.always)
    def classify(
        mut self, line: Span[UInt8, _], ctx: ParseContext
    ) raises -> LineAction:
        """Decide how the reader should handle the current line before
        splitting it into fields.
        """
        if len(line) == 0:
            return LineAction.SKIP
        return LineAction.YIELD


struct FieldOffsets[MAX: Int = 64](Copyable, Movable, Sized):
    """Store start and exclusive end offsets in byte pairs. The first MAX
    fields fit inline. Additional offsets use spill storage.
    """

    var _data: Array[Int, Self.MAX * 2]
    var _num_fields: Int
    var spill: List[Int]
    """Additional field boundaries beyond inline storage."""

    @inline(.always)
    def __init__(out self):
        """Start with no recorded fields."""
        self._data = Array[Int, Self.MAX * 2](fill=0)
        self._num_fields = 0
        self.spill = List[Int]()

    @inline(.always)
    def __len__(self) -> Int:
        """Count fields, rather than individual start and end offsets."""
        return self._num_fields

    def reset(mut self):
        """Clear field boundaries for reuse on the next line."""
        self._num_fields = 0
        self.spill.clear()

    @inline(.always)
    def _short_line(mut self, var mask: UInt64, size: Int):
        """A line shorter than one vector has at most simd_width fields."""
        self.reset()
        mask &= (UInt64(1) << UInt64(size)) - 1
        var start = 0
        comptime if Self.MAX >= simd_width:
            # There is room for every separator and the final field.
            var i = 0
            while mask:
                var stop = Int(count_trailing_zeros(mask))
                self._data[i] = start
                self._data[i + 1] = stop
                i += 2
                start = stop + 1
                mask &= mask - 1
            self._data[i] = start
            self._data[i + 1] = size
            self._num_fields = i // 2 + 1
        else:
            while mask:
                var stop = Int(count_trailing_zeros(mask))
                self._push(start, stop)
                start = stop + 1
                mask &= mask - 1
            self._push(start, size)

    @inline(.always)
    def _push(mut self, start: Int, end: Int):
        if self._num_fields < Self.MAX:
            self._data[self._num_fields * 2] = start
            self._data[self._num_fields * 2 + 1] = end
        else:
            if self._num_fields == Self.MAX:
                self.spill.extend(Span(self._data))
            self.spill.append(start)
            self.spill.append(end)
        self._num_fields += 1


@inline(.always)
def _fill_offsets[
    O: Origin, MAX: Int
](line: Span[Byte, O], delimiter: Byte, mut offsets: FieldOffsets[MAX]):
    """Scan `line` for `delimiter` and write field boundaries into `offsets`.

    Reuse spill storage for wide rows. Works over any span origin — the caller owns the buffer.
    Handles trailing delimiters (appends one empty final field).
    """
    offsets.reset()
    var n = len(line)
    var start = 0

    var i = 0
    comptime width = simd_width
    var pattern = SIMD[.uint8, width](delimiter)
    while i + width <= n:
        var chunk = line.unsafe_ptr().unsafe_load[width=width](i)
        var mask = UInt64(pack_bits(chunk.eq(pattern)))
        while mask:
            var stop = i + Int(count_trailing_zeros(mask))
            offsets._push(start, stop)
            start = stop + 1
            mask &= mask - 1
        i += width
    while i < n:
        if line[i] == delimiter:
            offsets._push(start, i)
            start = i + 1
        i += 1
    offsets._push(start, n)


# ---------------------------------------------------------------------------
# DelimitedView — zero-copy, NOT thread-safe, NOT to be stored
# ---------------------------------------------------------------------------


@fieldwise_init
struct DelimitedView[O: ImmOrigin, MAX: Int = 64](
    Copyable, Movable, Sized, Writable
):
    """Borrow raw field bytes and boundaries until the reader advances. Copy
    fields you need to keep or request a DelimitedRecord.
    """

    var _line: Span[Byte, Self.O]
    var _offsets: Span[Int, Self.O]
    var ctx: ParseContext
    """Source location for reporting field errors."""

    def num_fields(self) -> Int:
        """Count fields in this row, including empty fields."""
        return len(self._offsets) // 2

    def __len__(self) -> Int:
        """Count fields in this row, including empty fields."""
        return self.num_fields()

    @inline(.always)
    def get_span(self, idx: Int) -> Span[Byte, Self.O]:
        """Borrow bytes at a known valid zero-based index. Use `get()` for an
        optional column to distinguish absence from an empty field.
        """
        return self._line[self._offsets[2 * idx] : self._offsets[2 * idx + 1]]

    def get(self, idx: Int) -> Optional[Span[Byte, Self.O]]:
        """Borrow the requested field or return None for an out-of-range
        index.
        """
        if idx < 0 or idx >= len(self):
            return None
        return self.get_span(idx)

    def validate(self) raises ParseError:
        """Structural validation is complete when the view is returned."""
        pass

    @inline(.always)
    def to_record(self) -> DelimitedRecord[Self.MAX]:
        """Copy the row and its boundaries into independent storage."""
        return DelimitedRecord[Self.MAX](self)

    def write_to[w: Writer](self, mut writer: w):
        """Write the row text to the supplied writer."""
        writer.write(StringSpan(unsafe_from_utf8=self._line))


struct DelimitedRecord[MAX: Int = 64](Copyable, Movable, Sized, Writable):
    """Own a row independently of the input buffer. Reuse its storage only after
    finishing all borrowed field access.
    """

    # Small rows need no heap storage. Larger rows reuse both backing lists.
    comptime INLINE_BYTES = 32
    """Number of row bytes that fit without a separate allocation."""
    comptime INLINE_FIELDS = 8
    """Number of field boundaries stored inline as pairs."""
    var _bytes: Array[Byte, Self.INLINE_BYTES]
    var _long: List[Byte]
    var _size: Int
    var _small: Array[Int, 2 * Self.INLINE_FIELDS]
    var _count: Int
    var _wide: List[Int]

    @inline(.always)
    def __init__(out self):
        """Create an empty record suitable for read_into()."""
        self._bytes = Array[Byte, Self.INLINE_BYTES](fill=0)
        self._long = List[Byte]()
        self._size = 0
        self._small = Array[Int, 2 * Self.INLINE_FIELDS](fill=0)
        self._count = 0
        self._wide = List[Int]()

    @inline(.always)
    def __init__(out self, view: DelimitedView[_, Self.MAX]):
        """Copy a borrowed row and its field boundaries into owned storage."""
        self = Self()
        self.replace(view)

    @inline(.always)
    def replace(mut self, view: DelimitedView[_, Self.MAX]):
        """Replace the stored bytes and offsets from a borrowed row."""
        self._size = len(view._line)
        self._count = len(view)
        self._long.clear()
        self._wide.clear()
        if self._size <= Self.INLINE_BYTES:
            unsafe_memcpy(
                dest=Span(self._bytes).unsafe_ptr(),
                src=view._line.unsafe_ptr(),
                count=self._size,
            )
        else:
            self._long.extend(view._line)
        if self._count <= Self.INLINE_FIELDS:
            unsafe_memcpy(
                dest=Span(self._small).unsafe_ptr(),
                src=view._offsets.unsafe_ptr(),
                count=2 * self._count,
            )
        else:
            self._wide.extend(view._offsets)

    def num_fields(self) -> Int:
        """Count fields in this row, including empty fields."""
        return self._count

    def __len__(self) -> Int:
        """Count fields in this row, including empty fields."""
        return self.num_fields()

    @inline(.always)
    def _line(self) -> Span[Byte, origin_of(self, self._long[0])]:
        if self._size <= Self.INLINE_BYTES:
            return Span(self._bytes)[: self._size]
        return Span(self._long)

    @inline(.always)
    def get_span(self, idx: Int) -> Span[Byte, origin_of(self, self._long[0])]:
        """Borrow field bytes at a valid zero-based index. Use get() if the
        column may be absent.
        """
        if self._count <= Self.INLINE_FIELDS:
            return self._line()[self._small[2 * idx] : self._small[2 * idx + 1]]
        return self._line()[self._wide[2 * idx] : self._wide[2 * idx + 1]]

    def __getitem__(ref self, idx: Int) -> BString:
        """Copy the field at a valid zero-based index."""
        return BString(self.get_span(idx))

    def get(ref self, idx: Int) -> Optional[BString]:
        """Copy the requested field or return None for an out-of-range index."""
        if idx < 0 or idx >= len(self):
            return None
        return self[idx]

    def write_to[w: Writer](self, mut writer: w):
        """Write the row text to the supplied writer."""
        writer.write(StringSpan(unsafe_from_utf8=self._line()))


struct DelimitedReader[
    R: Readable = GzipDecoder[],
    P: LinePolicy = DefaultLinePolicy,
    MAX: Int = 64,
    flexible: Bool = False,
    bed_space: Bool = False,
](Movable):
    """Read tab-separated rows or choose a single-byte delimiter.

    An empty field is present with length zero. A missing column returns None
    from `get()`. Quotation marks are ordinary bytes and cannot protect a
    delimiter.

    Fields are unquoted. MAX controls inline storage, not the column count.

    Set has_header to keep the first header separately. Borrow fields with
    get() when a column might be absent. Use next_record() for owned data.

    ```mojo
    from blazeseq import DelimitedReader

    var reader = DelimitedReader("samples.tsv", has_header=True)
    while case .some(row) = reader.next_view():
        if case .some(field) = row.get(0):
            print(len(field))
    ```
    """

    var lines: LineIterator[Self.R]
    """Buffered line source backing the current row."""
    var policy: Self.P
    """Classification rules for headers, metadata and data lines."""
    var _delimiter: Byte
    var _record_number: Int
    var _header: Optional[DelimitedRecord[Self.MAX]]
    var _expected: Int
    var _offsets: FieldOffsets[Self.MAX]
    var stopped: Bool
    """Whether the line policy has ended iteration."""
    var failed: Bool
    """Whether parsing has stopped due to an error."""

    def __init__(
        out self,
        var reader: Self.R,
        delimiter: Byte = 9,
        has_header: Bool = False,
        *,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
    ) raises:
        """Take ownership of a byte source for delimited input.

        Args:
            reader: Input stream positioned at the first byte.
            delimiter: Single separator byte. Defaults to a tab.
            has_header: Keep the header separately from data rows.
            capacity: Initial input buffer size in bytes.
            max_capacity: Buffer growth limit in bytes.

        Raises:
            Error: Invalid settings or failure to initialize the input stream.
        """
        comptime assert Self.MAX > 0
        if (
            capacity <= 0
            or max_capacity < capacity
            or max_capacity > MAX_CAPACITY
        ):
            raise Error("Invalid delimited buffer capacity")
        self.lines = LineIterator(reader^, capacity, True, max_capacity)
        self.policy = Self.P()
        self._delimiter = delimiter
        self._record_number = 0
        self._expected = 0
        self._header = None
        self._offsets = FieldOffsets[Self.MAX]()
        self.stopped = False
        self.failed = False
        if has_header:
            if case .some(header) = self.next_view():
                var owned = header.to_record()
                self._header = owned^
                self._record_number = 0

    def __init__(
        out self: DelimitedReader[
            GzipDecoder[],
            Self.P,
            Self.MAX,
            Self.flexible,
            Self.bed_space,
        ],
        path: String,
        *,
        threads: Int = 1,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
        delimiter: Byte = 9,
        has_header: Bool = False,
    ) raises:
        """Open a plain or gzip-compressed delimited file.

        Args:
            path: Input filename. Compression is detected from the contents.
            threads: Decompression budget. One selects serial input.
            capacity: Initial input buffer size in bytes.
            max_capacity: Buffer growth limit in bytes.
            delimiter: Single separator byte. Defaults to a tab.
            has_header: Keep the header separately from data rows.

        Raises:
            Error: Invalid settings or failure to initialize the input stream.
        """
        self = type_of(self)(
            GzipDecoder(path, threads=threads),
            capacity=capacity,
            max_capacity=max_capacity,
            delimiter=delimiter,
            has_header=has_header,
        )

    def __init__(
        out self: DelimitedReader[
            GzipDecoder[],
            Self.P,
            Self.MAX,
            Self.flexible,
            Self.bed_space,
        ],
        var file: FileHandle,
        *,
        threads: Int = 1,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
        delimiter: Byte = 9,
        has_header: Bool = False,
    ) raises:
        """Take ownership and detect plain or gzip input at the current position.
        """
        self = type_of(self)(
            GzipDecoder(file^, threads=threads),
            capacity=capacity,
            max_capacity=max_capacity,
            delimiter=delimiter,
            has_header=has_header,
        )

    def header(ref self) -> Optional[DelimitedRecord[Self.MAX]]:
        """Return a copy of the parsed header, if present."""
        return self._header.copy()

    def has_more(self) -> Bool:
        """Report whether reading may continue. Only the next read
        establishes whether another record exists.
        """
        return not self.stopped and not self.failed and self.lines.has_more()

    @inline(.always)
    def _offset_span(
        ref[_] self,
    ) -> Span[Int, type_of(self.lines.buffer.view()).origin]:
        # Bind both offset stores to the same buffer borrow
        # as the input bytes. Neither can be resized while that borrow lives.
        comptime O = type_of(self.lines.buffer.view()).origin
        if len(self._offsets) > Self.MAX:
            return Span[Int, O](
                unsafe_ptr=Span(self._offsets.spill)
                .unsafe_ptr()
                .unsafe_mut_cast[False]()
                .unsafe_origin_cast[O](),
                length=len(self._offsets.spill),
            )
        return Span[Int, O](
            unsafe_ptr=Span(self._offsets._data)
            .unsafe_ptr()
            .unsafe_mut_cast[False]()
            .unsafe_origin_cast[O](),
            length=2 * len(self._offsets),
        )

    @inline(.always)
    def next_view(
        mut self,
    ) raises ParseError -> Optional[
        DelimitedView[type_of(self.lines.buffer.view()).origin, Self.MAX]
    ]:
        """Borrow the next row until the reader advances. Return None at EOF
        and raise ParseError on a read or parsing failure. Use
        next_record() to keep the data.
        """
        if self.failed:
            raise ParseError("Input previously failed", self._record_number + 1)
        if self.stopped:
            return None
        self.failed = True
        while True:
            var ctx = ParseContext(
                self._record_number + 1,
                self.lines.get_line_number() + 1,
                Int64(self.lines.stream_position()),
            )
            try:
                # For a complete short line, find LF and field boundaries
                # in one load. Never load across the initialized prefix.
                var data: Optional[type_of(self.lines.buffer.view())]
                var mask: UInt64 = 0
                var at = -1
                comptime if Self.P == DefaultLinePolicy:
                    var raw = self.lines.buffer.view()
                    if len(raw) >= simd_width:
                        var chunk = raw.unsafe_ptr().unsafe_load[
                            width=simd_width
                        ]()
                        var lf = UInt64(
                            pack_bits(chunk.eq(SIMD[.uint8, simd_width](10)))
                        )
                        if lf:
                            at = Int(count_trailing_zeros(lf))
                            var delimiter = SIMD[.uint8, simd_width](
                                self._delimiter
                            )
                            mask = UInt64(pack_bits(chunk.eq(delimiter)))
                if at >= 0:
                    data = self.lines._take_buffered_line(at)
                else:
                    data = self.lines.read_line()
                if not data:
                    self.stopped = True
                    self.failed = False
                    return None
                var line = data.take()
                var action = self.policy.classify(line, ctx)
                if action == LineAction.STOP:
                    self.stopped = True
                    self.failed = False
                    return None
                if action == LineAction.SKIP or action == LineAction.METADATA:
                    continue
                if at >= 0:
                    self._offsets._short_line(mask, len(line))
                else:
                    _fill_offsets(line, self._delimiter, self._offsets)
                comptime if Self.bed_space:
                    if len(self._offsets) == 1:
                        _split_spaces(line, self._offsets)
                var n = len(self._offsets)
                if self._expected == 0:
                    self._expected = n
                comptime if not Self.flexible:
                    if self._expected != n:
                        raise Error(
                            "Delimited row has inconsistent number of fields"
                        )
                # Both spans are owned by this reader. Borrow the input storage
                # so no refill or offset mutation can overlap a live view.
                var bytes = line
                if action == LineAction.HEADER:
                    var header = DelimitedView[
                        type_of(self.lines.buffer.view()).origin, Self.MAX
                    ](bytes, self._offset_span(), ctx)
                    var owned = header.to_record()
                    self._header = owned^
                    continue
                self._record_number += 1
                self.failed = False
                return DelimitedView[
                    type_of(self.lines.buffer.view()).origin, Self.MAX
                ](bytes, self._offset_span(), ctx)
            except err:
                raise field_error(ctx, String(err))

    @inline(.always)
    def next_record(
        mut self,
    ) raises ParseError -> Optional[DelimitedRecord[Self.MAX]]:
        """Copy the next row into an independent record. Return None at EOF
        and propagate parsing errors.
        """
        if case .some(row) = self.next_view():
            return row.to_record()
        return None

    @inline(.always)
    def read_into(
        mut self, mut record: DelimitedRecord[Self.MAX]
    ) raises ParseError -> Bool:
        """Replace the supplied record, reusing its storage. Return False at
        EOF. Parse errors propagate to the caller.
        """
        if case .some(row) = self.next_view():
            record.replace(row)
            return True
        return False

    def views(
        mut self,
    ) -> _DelimitedViews[
        Self.R, Self.P, Self.MAX, Self.flexible, Self.bed_space, origin_of(self)
    ]:
        """Iterate over borrowed rows. Consume each before advancing. Use
        next_view() for explicit error handling.
        """
        return _DelimitedViews(Pointer(to=self))

    def records(
        mut self,
    ) -> _DelimitedRecords[
        Self.R, Self.P, Self.MAX, Self.flexible, Self.bed_space, origin_of(self)
    ]:
        """Iterate over owned records that survive the next read. Use
        next_record() to propagate errors.
        """
        return _DelimitedRecords(Pointer(to=self))


@fieldwise_init
struct _DelimitedViews[
    R: Readable,
    P: LinePolicy,
    MAX: Int,
    flexible: Bool,
    bed_space: Bool,
    o: MutOrigin,
](Movable):
    var src: Pointer[
        DelimitedReader[
            Self.R, Self.P, Self.MAX, Self.flexible, Self.bed_space
        ],
        Self.o,
    ]

    def __iter__(var self) -> Self:
        """Continue from the current reader position."""
        return self^

    @inline(.always)
    def __next__(
        mut self,
    ) raises StopIteration -> DelimitedView[
        type_of(self.src[].lines.buffer.view()).origin, Self.MAX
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
struct _DelimitedRecords[
    R: Readable,
    P: LinePolicy,
    MAX: Int,
    flexible: Bool,
    bed_space: Bool,
    o: MutOrigin,
](Movable):
    var src: Pointer[
        DelimitedReader[
            Self.R, Self.P, Self.MAX, Self.flexible, Self.bed_space
        ],
        Self.o,
    ]

    def __iter__(var self) -> Self:
        """Continue from the current reader position."""
        return self^

    @inline(.always)
    def __next__(mut self) raises StopIteration -> DelimitedRecord[Self.MAX]:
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


def _split_spaces[
    MAX: Int
](line: Span[Byte, _], mut offsets: FieldOffsets[MAX]):
    offsets.reset()
    var i = 0
    while i < len(line):
        if line[i] == 32:
            i += 1
            continue
        var start = i
        while i < len(line) and line[i] != 32:
            i += 1
        offsets._push(start, i)
