from blazeseq.errors import _report_diagnostic
from std.collections import List
from std.collections.string import String
from std.iter import Iterator
from std.collections import Array

from blazeseq.byte_string import BString
from blazeseq.CONSTS import EOF
from blazeseq.io.buffered import EOFError, LineIterator
from blazeseq.io.readers import Reader
from std.memory import pack_bits
from std.bit import count_trailing_zeros
from blazeseq.CONSTS import simd_width
from blazeseq.errors import ParseContext, raise_parse_error


# ---------------------------------------------------------------------------
# FieldOffsets — stack-allocated field boundary table
# ---------------------------------------------------------------------------


trait LinePolicy(
    Copyable,
    Deinitable,
    Movable,
    TrivialRegisterPassable,
):
    """Classify a raw line before it reaches the data-row path.

    The DelimitedReader calls `classify()` on every line. The returned
    `LineDisposition` controls what happens next:

      YIELD    — hand the line to the field-splitting path as a normal row.
      SKIP     — discard the line and advance.
      METADATA — route the line to `handle_metadata()` then advance.
      HEADER   — parse the line as column names then advance.
      STOP     — terminate iteration immediately (e.g. embedded FASTA block).
    """

    def __init__(out self):
        ...

    @inline(.always)
    def classify(self, line: Span[UInt8, _]) -> LineAction:
        ...


@fieldwise_init
struct LineAction(
    Copyable, Equatable, Movable, TrivialRegisterPassable, Writable
):
    """The action a LinePolicy returns for a given line."""

    var _tag: UInt8

    comptime YIELD = Self(0)  # pass to caller as a data row
    comptime SKIP = Self(1)  # discard silently
    comptime METADATA = Self(2)  # structured content; route to metadata handler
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
    def classify(self, line: Span[UInt8, _]) -> LineAction:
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

    @inline(.always)
    def __init__(out self):
        self._data = Array[Int, Self.MAX * 2](fill=0)
        self._num_fields = 0

    @inline(.always)
    def __len__(self) -> Int:
        return self._num_fields

    @inline(.always)
    def start(self, i: Int) -> Int:
        return self._data[i * 2]

    @inline(.always)
    def end(self, i: Int) -> Int:
        return self._data[i * 2 + 1]

    @inline(.always)
    def _push(mut self, start: Int, end: Int):
        if self._num_fields < Self.MAX:
            self._data[self._num_fields * 2] = start
            self._data[self._num_fields * 2 + 1] = end
            self._num_fields += 1


# ---------------------------------------------------------------------------
# _fill_offsets — shared parse kernel (no allocation)
# ---------------------------------------------------------------------------


@inline(.always)
def _fill_offsets[
    O: Origin, MAX: Int
](line: Span[Byte, O], delimiter: Byte, mut offsets: FieldOffsets[MAX]):
    """Scan `line` for `delimiter` and write field boundaries into `offsets`.

    Zero allocations. Works over any span origin — the caller owns the buffer.
    Handles trailing delimiters (appends one empty final field).
    """
    offsets._num_fields = 0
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


struct DelimitedView[
    O: Origin,
    MAX: Int = 64,
](Movable, Sized, Writable):
    """A non-owning view over one delimited row.

    Holds a `Span` into the *reader's internal buffer* and a stack-allocated
    `FieldOffsets`. No heap allocation is made.

    **Lifetime contract**: the view is invalidated the moment `LineIterator`
    advances (i.e. on the next `next_line()` call or any buffer compaction).
    Never store a `DelimitedView`; call `.to_record()` if you need
    the record to outlive the current iteration step.

    Not thread-safe — the backing span is a raw pointer into the reader buffer.
    """

    var _line: Span[UInt8, Self.O]
    var _offsets: FieldOffsets[Self.MAX]
    var _delimiter: Byte

    @inline(.always)
    def __init__(out self, line: Span[UInt8, Self.O], delimiter: UInt8):
        self._line = line
        self._offsets = FieldOffsets[Self.MAX]()
        _fill_offsets(line, delimiter, self._offsets)
        self._delimiter = delimiter

    @inline(.always)
    def num_fields(self) -> Int:
        return len(self._offsets)

    @inline(.always)
    def __len__(self) -> Int:
        return len(self._offsets)

    @inline(.always)
    def get_span(self, idx: Int) -> Span[UInt8, Self.O]:
        """Zero-copy view of field `idx`. Same lifetime as this view."""
        return self._line[self._offsets.start(idx) : self._offsets.end(idx)]

    @inline(.always)
    def get(self, idx: Int) -> Optional[Span[UInt8, Self.O]]:
        if idx < 0 or idx >= len(self._offsets):
            return None
        return self.get_span(idx)

    @inline(.always)
    def to_record(deinit self) -> DelimitedRecord[Self.MAX]:
        """Copy the backing bytes and offsets into an owned `DelimitedRecord`.

        One `BString` allocation; offsets are copied by value (stack to stack).
        Call this when the record must outlive the current iteration step.
        """
        return DelimitedRecord[Self.MAX](self^)

    def write_to[w: Writer](self, mut writer: w):
        for i in range(len(self._offsets)):
            if i > 0:
                writer.write(self._delimiter)
            writer.write(String(self.get_span(i)))


# ---------------------------------------------------------------------------
# DelimitedRecord — owned, storeable, sendable
# ---------------------------------------------------------------------------


struct DelimitedRecord[MAX: Int = 64](Copyable, Movable, Sized, Writable):
    """An owned, heap-allocated delimited row.

    Created either directly (when ownership is needed from the start) or via
    `DelimitedView.to_record()`. Holds exactly one `BString` (the raw
    line bytes) and a stack-allocated `FieldOffsets`.

    Field access via `get_span()` is zero-copy into the owned `BString`.
    """

    var _line: BString
    var _offsets: FieldOffsets[Self.MAX]

    @inline(.always)
    def __init__(out self):
        self._line = BString()
        self._offsets = FieldOffsets[Self.MAX]()

    @inline(.always)
    def __init__(out self, var view: DelimitedView[_, Self.MAX]):
        """Materialize from a view — one `BString` unsafe_alloc, offsets copied by value.
        """
        # TODO: use Move instead of a copy, Lifetime Issue here
        self._line = BString(view._line)
        self._offsets = view._offsets.copy()

    @inline(.always)
    def num_fields(self) -> Int:
        return len(self._offsets)

    @inline(.always)
    def __len__(self) -> Int:
        return len(self._offsets)

    @inline(.always)
    def get_span(ref self, idx: Int) -> Span[UInt8, origin_of(self._line)]:
        """Zero-copy view of field `idx`. Lifetime tied to this record."""
        return self._line.as_span()[
            self._offsets.start(idx) : self._offsets.end(idx)
        ]

    @inline(.always)
    def __getitem__(ref self, idx: Int) -> BString:
        """Owned copy of field `idx`. Prefer `get_span()` in hot paths."""
        return BString(self.get_span(idx))

    def get(ref self, idx: Int) -> Optional[BString]:
        if idx < 0 or idx >= len(self._offsets):
            return None
        return BString(self.get_span(idx))

    def write_to[w: Writer](ref self, mut writer: w):
        for i in range(len(self._offsets)):
            if i > 0:
                writer.write("\t")
            writer.write(String(self.get_span(i)))


# ---------------------------------------------------------------------------
# DelimitedReader
# ---------------------------------------------------------------------------


struct DelimitedReader[
    R: Reader, P: LinePolicy = DefaultLinePolicy, MAX: Int = 64
](Movable):
    """Generic delimited-file reader over a `Reader`.

    Suitable for uncomplicated delimited files without quoting (no quoting, no escaping), FAI, BED, GFF, and similar bioinformatic formats.

    The hot path — `next_view()` / `for view in dr.views()` — yields a
    `DelimitedView` with **zero heap allocations** per row: the span
    lives in the reader's internal buffer and the offsets are stack-allocated.

    Call `.to_record()` on the view when you need the record to outlive the
    current iteration step; `next_record()` / `for record in dr.records()` do
    this automatically (one `BString` unsafe_alloc per row).

    `for view in dr` (i.e. `__iter__`) defaults to the zero-copy view path.

    Example — filter without allocating on every row:
        ```mojo
        from blazeseq.io import DelimitedReader, FileReader
        from std.pathlib import Path
        from blazeseq.io import DelimitedRecord

        var reader = FileReader(Path("data.tsv"))
        var dr = DelimitedReader[FileReader](reader^, has_header=True)
        var results = List[DelimitedRecord[64]]()
        while dr.has_more():
            var view = dr.next_view()
            if String(view.get_span(2)) == "homo_sapiens":
                results.append(view^.to_record())  # unsafe_alloc only on match
        ```
    """

    var lines: LineIterator[Self.R]
    var policy: Self.P
    var _delimiter: UInt8
    var _record_number: Int
    var _has_header: Bool
    var _header: Optional[DelimitedRecord[Self.MAX]]
    var _expected_num_fields: Int

    def __init__(
        out self,
        var reader: Self.R,
        delimiter: Byte = Byte(ord("\t")),  # ord("\t")
        has_header: Bool = False,
    ) raises:
        self.lines = LineIterator(reader^)
        self._delimiter = delimiter
        self._record_number = 0
        self._has_header = has_header
        self._header = None
        self._expected_num_fields = 0
        self.policy = Self.P()

        if self._has_header:
            var data = self._next_data_line()
            if not data:
                return
            var line = data.take()
            var header = DelimitedView[
                type_of(self.lines.buffer.view()).origin, Self.MAX
            ](line, self._delimiter)
            self._expected_num_fields = header.num_fields()
            self._header = header^.to_record()

    @inline(.always)
    def has_more(self) -> Bool:
        return self.lines.has_more()

    @inline(.always)
    def _parse_context(ref self) -> ParseContext:
        return ParseContext(
            self._record_number,
            self.lines.get_line_number(),
            self.lines.get_file_position(),
        )

    def header(ref self) -> Optional[DelimitedRecord[Self.MAX]]:
        """Copy of the stored header record, if present."""
        return self._header.copy()

    # ------------------------------------------------------------------
    # Hot path: zero-copy view
    # ------------------------------------------------------------------

    def next_view(
        mut self,
    ) raises -> DelimitedView[
        type_of(self.lines.buffer.view()).origin, Self.MAX
    ]:
        var row = self.read_view()
        if row:
            return row.take()
        raise EOFError()

    def read_view(
        mut self,
    ) raises -> Optional[
        DelimitedView[type_of(self.lines.buffer.view()).origin, Self.MAX]
    ]:
        """Return the next row as a zero-copy `DelimitedView`.

        The view borrows from the reader's internal line buffer and is
        invalidated on the next call to any advancing method. Call
        `.to_record()` to obtain an owned `DelimitedRecord`.

        Returns None at end of input.
        """
        var data = self._next_data_line()
        if not data:
            return None
        var line = data.take()
        var view = DelimitedView[
            type_of(self.lines.buffer.view()).origin, Self.MAX
        ](line, self._delimiter)
        if self._expected_num_fields == 0:
            self._expected_num_fields = view.num_fields()
        elif self._expected_num_fields != view.num_fields():
            raise_parse_error(
                self._parse_context(),
                "Delimited row has inconsistent number of fields",
            )
        self._record_number += 1
        return view^

    # ------------------------------------------------------------------
    # Convenience: owned record (one BString allocation per row)
    # ------------------------------------------------------------------

    def next_record(mut self) raises -> DelimitedRecord[Self.MAX]:
        """Return the next row as an owned `DelimitedRecord`.

        Convenience wrapper around `next_view().to_record()`.
        Raises EOFError at end of input.
        """
        return self.next_view().to_record()

    # ------------------------------------------------------------------
    # Iterators
    # ------------------------------------------------------------------

    def views(
        mut self,
    ) -> _DelimitedViewIter[Self.R, Self.P, Self.MAX, origin_of(self)]:
        """Iterator yielding zero-copy `DelimitedView`s."""
        return _DelimitedViewIter[Self.R, Self.P, Self.MAX, origin_of(self)](
            Pointer(to=self)
        )

    def records(
        mut self,
    ) -> _DelimitedRecordIter[Self.R, Self.P, Self.MAX, origin_of(self)]:
        """Iterator yielding owned `DelimitedRecord`s."""
        return _DelimitedRecordIter[Self.R, Self.P, Self.MAX, origin_of(self)](
            Pointer(to=self)
        )

    def __iter__(
        mut self,
    ) -> _DelimitedViewIter[Self.R, Self.P, Self.MAX, origin_of(self)]:
        """Default iteration yields zero-copy views."""
        return self.views()

    # ------------------------------------------------------------------
    # Internal helpers
    # ------------------------------------------------------------------

    def _next_data_line(
        mut self,
    ) raises -> Optional[Span[UInt8, type_of(self.lines.buffer.view()).origin]]:
        """Return the next line to treat as a data row.

        Dispatches on policy.classify(): YIELD -> return; SKIP -> continue;
        METADATA -> handle_metadata then continue; HEADER -> _parse_header_from
        then continue. STOP and clean exhaustion return None.
        """
        while case .some(line) = self.lines.read_line():
            var action = self.policy.classify(line)
            match action:
                case == LineAction.YIELD:
                    return line
                case == LineAction.SKIP | == LineAction.METADATA:
                    continue
                case == LineAction.HEADER:
                    var header = DelimitedView[
                        type_of(self.lines.buffer.view()).origin, Self.MAX
                    ](line, self._delimiter)
                    self._expected_num_fields = header.num_fields()
                    self._header = header^.to_record()
                    continue
                case _:
                    return None
        return None


struct _DelimitedViewIter[
    R: Reader,
    P: LinePolicy,
    MAX: Int,
    origin: MutOrigin,
](Movable):
    """Yields `DelimitedView` — no heap allocation per row."""

    var _src: Pointer[DelimitedReader[Self.R, Self.P, Self.MAX], Self.origin]

    def __init__(
        out self,
        src: Pointer[DelimitedReader[Self.R, Self.P, Self.MAX], Self.origin],
    ):
        self._src = src

    def __iter__(ref self) -> Self:
        return Self(self._src)

    @inline(.always)
    def __has_next__(self) -> Bool:
        return self._src[].has_more()

    @inline(.always)
    def __next__(
        mut self,
    ) raises StopIteration -> type_of(self._src[].next_view()):
        try:
            return self._src[].next_view()
        except e:
            var msg = String(e)
            if msg == EOF or msg.startswith(EOF):
                raise StopIteration()
            else:
                _report_diagnostic(msg)
                raise StopIteration()


# ---------------------------------------------------------------------------
# Iterator — owned records (one BString allocation per row)
# ---------------------------------------------------------------------------


struct _DelimitedRecordIter[
    R: Reader,
    P: LinePolicy,
    MAX: Int,
    origin: MutOrigin,
](Movable):
    """Yields owned `DelimitedRecord`s — use when records must be stored."""

    comptime Element = DelimitedRecord[Self.MAX]

    var _src: Pointer[DelimitedReader[Self.R, Self.P, Self.MAX], Self.origin]

    def __init__(
        out self,
        src: Pointer[DelimitedReader[Self.R, Self.P, Self.MAX], Self.origin],
    ):
        self._src = src

    def __iter__(ref self) -> Self:
        return Self(self._src)

    @inline(.always)
    def __has_next__(self) -> Bool:
        return self._src[].has_more()

    @inline(.always)
    def __next__(mut self) raises StopIteration -> Self.Element:
        try:
            return self._src[].next_record()
        except e:
            var msg = String(e)
            if msg == EOF or msg.startswith(EOF):
                raise StopIteration()
            else:
                _report_diagnostic(msg)
                raise StopIteration()
