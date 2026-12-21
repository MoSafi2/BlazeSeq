from blazeseq.errors import _report_diagnostic
from std.collections import List
from std.collections.string import String, StringSpan
from std.collections import Array

from blazeseq.byte_string import BString
from blazeseq.CONSTS import DEFAULT_CAPACITY, MAX_CAPACITY
from blazeseq.io.fields import field_error
from blazeseq.io.compression import GzipReader
from blazeseq.io.readers import FileReader
from blazeseq.io.buffered import LineIterator
from blazeseq.io.readers import Reader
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
        ...

    @inline(.always)
    def classify(
        mut self, line: Span[UInt8, _], ctx: ParseContext
    ) raises -> LineAction:
        ...


@fieldwise_init
struct LineAction(
    Copyable, Equatable, Movable, TrivialRegisterPassable, Writable
):
    """The action a LinePolicy returns for a given line."""

    var _tag: UInt8

    comptime YIELD = Self(0)  # pass to caller as a data row
    comptime SKIP = Self(1)  # discard silently
    comptime METADATA = Self(2)  # structured content; consumed by the policy
    comptime HEADER = Self(3)  # column-name line; parse field names from it
    comptime STOP = Self(4)  # terminate iteration (e.g. ##FASTA in GFF3)

    def __eq__(self, other: Self) -> Bool:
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
        if len(line) == 0:
            return LineAction.SKIP
        return LineAction.YIELD


struct FieldOffsets[MAX: Int = 64](Copyable, Movable, Sized):
    """Stack-allocated flat array of (start, end) byte pairs for up to MAX fields.

    Layout: [start0, end0, start1, end1, …]  — avoids a separate count field
    at the cost of doubling the index arithmetic, which is branch-free.
    """

    var _data: Array[Int, Self.MAX * 2]
    var _num_fields: Int
    var spill: List[Int]

    @inline(.always)
    def __init__(out self):
        self._data = Array[Int, Self.MAX * 2](fill=0)
        self._num_fields = 0
        self.spill = List[Int]()

    @inline(.always)
    def __len__(self) -> Int:
        return self._num_fields

    def reset(mut self):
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
    """Borrow row bytes and field boundaries until the reader advances."""

    var _line: Span[Byte, Self.O]
    var _offsets: Span[Int, Self.O]
    var ctx: ParseContext

    def num_fields(self) -> Int:
        """Count fields, including extra columns."""
        return len(self._offsets) // 2

    def __len__(self) -> Int:
        return self.num_fields()

    @inline(.always)
    def get_span(self, idx: Int) -> Span[Byte, Self.O]:
        return self._line[self._offsets[2 * idx] : self._offsets[2 * idx + 1]]

    def get(self, idx: Int) -> Optional[Span[Byte, Self.O]]:
        """Return the field at a zero-based index, or None if absent."""
        if idx < 0 or idx >= len(self):
            return None
        return self.get_span(idx)

    def validate(self) raises ParseError:
        """Structural validation is complete when the view is returned."""
        pass

    @inline(.always)
    def to_record(self) -> DelimitedRecord[Self.MAX]:
        """Materialize an independent record before advancing the reader."""
        return DelimitedRecord[Self.MAX](self)

    def write_to[w: Writer](self, mut writer: w):
        writer.write(StringSpan(unsafe_from_utf8=self._line))


struct DelimitedRecord[MAX: Int = 64](Copyable, Movable, Sized, Writable):
    """Independent row with reusable byte and field storage."""

    # Small rows need no heap storage. Larger rows reuse both backing lists.
    comptime INLINE_BYTES = 32
    comptime INLINE_FIELDS = 8
    var _bytes: Array[Byte, Self.INLINE_BYTES]
    var _long: List[Byte]
    var _size: Int
    var _small: Array[Int, 2 * Self.INLINE_FIELDS]
    var _count: Int
    var _wide: List[Int]

    @inline(.always)
    def __init__(out self):
        self._bytes = Array[Byte, Self.INLINE_BYTES](fill=0)
        self._long = List[Byte]()
        self._size = 0
        self._small = Array[Int, 2 * Self.INLINE_FIELDS](fill=0)
        self._count = 0
        self._wide = List[Int]()

    @inline(.always)
    def __init__(out self, view: DelimitedView[_, Self.MAX]):
        self = Self()
        self.replace(view)

    @inline(.always)
    def replace(mut self, view: DelimitedView[_, Self.MAX]):
        """Copy a borrowed row into this record, reusing available storage."""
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
        """Count fields, including extra columns."""
        return self._count

    def __len__(self) -> Int:
        return self.num_fields()

    @inline(.always)
    def _line(self) -> Span[Byte, origin_of(self, self._long[0])]:
        if self._size <= Self.INLINE_BYTES:
            return Span(self._bytes)[: self._size]
        return Span(self._long)

    @inline(.always)
    def get_span(self, idx: Int) -> Span[Byte, origin_of(self, self._long[0])]:
        if self._count <= Self.INLINE_FIELDS:
            return self._line()[self._small[2 * idx] : self._small[2 * idx + 1]]
        return self._line()[self._wide[2 * idx] : self._wide[2 * idx + 1]]

    def __getitem__(ref self, idx: Int) -> BString:
        return BString(self.get_span(idx))

    def get(ref self, idx: Int) -> Optional[BString]:
        """Return the field at a zero-based index, or None if absent."""
        if idx < 0 or idx >= len(self):
            return None
        return self[idx]

    def write_to[w: Writer](self, mut writer: w):
        writer.write(StringSpan(unsafe_from_utf8=self._line()))


struct DelimitedReader[
    R: Reader = GzipReader[FileReader],
    P: LinePolicy = DefaultLinePolicy,
    MAX: Int = 64,
    flexible: Bool = False,
    bed_space: Bool = False,
](Movable):
    """Unquoted single-byte fields. MAX is inline storage, not a row limit."""

    var lines: LineIterator[Self.R]
    var policy: Self.P
    var _delimiter: Byte
    var _record_number: Int
    var _header: Optional[DelimitedRecord[Self.MAX]]
    var _expected: Int
    var _offsets: FieldOffsets[Self.MAX]
    var stopped: Bool
    var failed: Bool

    def __init__(
        out self,
        var reader: Self.R,
        delimiter: Byte = 9,
        has_header: Bool = False,
        *,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
    ) raises:
        """Consume the supplied byte source. Supply decompressed bytes for an injected reader."""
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
            GzipReader[FileReader],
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
        """Open a file and detect gzip from its contents. Opening can fail before the first read."""
        self = type_of(self)(
            GzipReader[FileReader](path, threads=threads),
            capacity=capacity,
            max_capacity=max_capacity,
            delimiter=delimiter,
            has_header=has_header,
        )

    def header(ref self) -> Optional[DelimitedRecord[Self.MAX]]:
        """Copy the optional header. The data stream starts after this row."""
        return self._header.copy()

    def has_more(self) -> Bool:
        """Check for remaining input. Use a checked read to distinguish clean EOF from failure."""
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
        """Borrow the next row until the reader advances. Return None at clean EOF.

        Raises:
            ParseError: The input cannot be read or parsed.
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
        """Return an independent record or None at clean EOF.

        Raises:
            ParseError: The input cannot be read or parsed.
        """
        if case .some(row) = self.next_view():
            return row.to_record()
        return None

    @inline(.always)
    def read_into(
        mut self, mut record: DelimitedRecord[Self.MAX]
    ) raises ParseError -> Bool:
        """Replace the destination on success. Return False at clean EOF.

        Raises:
            ParseError: The input cannot be read or parsed.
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
        """Iterate borrowed rows. A fetch error prints a diagnostic and stops iteration.
        """
        return _DelimitedViews(Pointer(to=self))

    def records(
        mut self,
    ) -> _DelimitedRecords[
        Self.R, Self.P, Self.MAX, Self.flexible, Self.bed_space, origin_of(self)
    ]:
        """Iterate owned records. Use next_record() to propagate errors.
        """
        return _DelimitedRecords(Pointer(to=self))


@fieldwise_init
struct _DelimitedViews[
    R: Reader,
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
        return self^

    @inline(.always)
    def __next__(
        mut self,
    ) raises StopIteration -> DelimitedView[
        type_of(self.src[].lines.buffer.view()).origin, Self.MAX
    ]:
        try:
            var data = self.src[].next_view()
            if data:
                return data.take()
        except err:
            _report_diagnostic(err)
        raise StopIteration()


@fieldwise_init
struct _DelimitedRecords[
    R: Reader,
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
        return self^

    @inline(.always)
    def __next__(mut self) raises StopIteration -> DelimitedRecord[Self.MAX]:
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
