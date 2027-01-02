from blazeseq.errors import _report_diagnostic
from std.ffi import external_call
from std.memory import MaybeUninit
from std.memory.alloc import alloc, Layout, ManagedAllocation
from std.memory import unsafe_memcpy, Pointer
from std.utils import StaticTuple
from std.builtin.builtin_slice import ContiguousSlice
from std.collections.string import StringSpan, String
from blazeseq.io.readers import (
    _FileReader,
    Readable,
    Destination,
    _Tail,
    read_into_span,
)
from blazeseq.io.writers import BufferedWriter
from blazeseq.CONSTS import *
from blazeseq.errors import buffer_capacity_error
from blazeseq.utils import memchr, memchr_scalar


from std.sys import (
    llvm_intrinsic,
    size_of,
)


@inline(.always)
def memmove[
    T: AnyType
](*, dest: Pointer[mut=True, T, _], src: Pointer[mut=False, T, _], count: Int,):
    """Copy `count * size_of[T]()` bytes from src to dest.

    Unlike `unsafe_memcpy`, the memory regions are allowed to overlap.

    Parameters:
        T: The element type.

    Args:
        dest: The destination pointer.
        src: The source pointer.
        count: The number of elements to copy.
    """
    var n = count * size_of[T]()
    if __is_run_in_comptime_interpreter:
        for i in range(n):
            dest.unsafe_bitcast[Byte]().unsafe_offset(i).unsafe_store(
                src.unsafe_bitcast[Byte]().unsafe_offset(i).unsafe_load()
            )
    else:
        llvm_intrinsic["llvm.memmove", NoneType](
            # <dest>, <src>, <len>, <isvolatile>
            dest.unsafe_bitcast[Byte](),
            src.unsafe_bitcast[Byte](),
            n,
            False,
        )


@fieldwise_init
struct LineIteratorError(
    Copyable,
    Deinitable,
    Equatable,
    Movable,
    TrivialRegisterPassable,
    Writable,
):
    """Distinguish a split line from EOF and an input failure.

    `next_complete_line()` raises these statuses. For INCOMPLETE_LINE,
    use `read_line()` to refill without losing the partial line. EOF means
    traversal is complete. OTHER indicates an input error.
    """

    var value: Int8
    """Numeric line scanner status."""
    comptime EOF = Self(0)
    """No further input is available."""
    comptime INCOMPLETE_LINE = Self(1)
    """The buffered line has no terminator yet."""
    comptime BUFFER_TOO_SMALL = Self(2)
    """A full buffer cannot hold the current line."""
    comptime OTHER = Self(3)
    """An unclassified line read failure."""
    comptime EMPTY_BUFFER = Self(4)
    """No buffered bytes are available to scan."""
    comptime SUCCESS = Self(5)
    """The line was read successfully."""

    def __eq__(self, other: Self) -> Bool:
        """Compare numeric scanner statuses."""
        return self.value == other.value

    def write_to(self, mut writer: Some[Writer]):
        """Write the name of this scanner status."""
        var msg: String
        if self.value == 0:
            msg = "LineIteratorError: EOF"
        elif self.value == 1:
            msg = "LineIteratorError: INCOMPLETE_LINE"
        elif self.value == 2:
            msg = "LineIteratorError: BUFFER_TOO_SMALL"
        elif self.value == 3:
            msg = "LineIteratorError: OTHER"
        elif self.value == 4:
            msg = "LineIteratorError: EMPTY_BUFFER"
        elif self.value == 5:
            msg = "LineIteratorError: SUCCESS"
        else:
            msg = "LineIteratorError: " + String(self.value)
        writer.write(msg)


@fieldwise_init
struct EOFError(TrivialRegisterPassable, Writable):
    """Raised when no more input is available (end of file or stream).

    Line and row accessors such as `next_line()` use this signal.
    Checked FASTQ reads and `read_line()` return None at exhaustion.
    """

    def write_to(self, mut writer: Some[Writer]):
        """Write the end-of-input diagnostic."""
        writer.write(EOF)


struct BufferedReader[R: Readable = _FileReader](
    Deinitable, Movable, Sized, Writable
):
    """Borrow the unread portion of a byte source from a reusable buffer.

    Given unread bytes ABCD, `view()` exposes ABCD without advancing. `take(2)`
    returns AB and leaves CD. Calling `consume(1)` then leaves D. Finish
    borrowed access before `compact_and_fill()` moves unread data and reads
    more input.
    """

    var source: Self.R
    """Underlying reader used to refill the buffer."""
    var _storage: ManagedAllocation[Byte]
    var _len: Int  # Buffer capacity
    var _head: Int
    var _end: Int
    var _is_eof: Bool
    var _stream_position: Int  # Bytes consumed/discarded from stream so far

    def __init__(
        out self: BufferedReader[_FileReader],
        var file: FileHandle,
        capacity: Int = DEFAULT_CAPACITY,
    ) raises:
        """Buffer raw bytes from an owned file at its current position."""
        self = type_of(self)(_FileReader(file^), capacity)

    def __init__(
        out self, var reader: Self.R, capacity: Int = DEFAULT_CAPACITY
    ) raises:
        """Take the reader and attempt an initial fill. Capacity counts bytes. The
        first read may provide fewer bytes than requested.
        """
        self.source = reader^
        if capacity < 0:
            raise Error("Negative buffer capacity")
        self._storage = alloc(Layout[Byte](length=capacity)).into_managed()
        self._len = capacity
        self._head = 0
        self._end = 0
        self._is_eof = False
        self._stream_position = 0
        self._initialize_tail()
        _ = self._fill_buffer()

    @inline(.always)
    def available(self) -> Int:
        """Current number of bytes in the buffer (same as `__len__`)."""
        return self._end - self._head

    @inline(.always)
    def consume(mut self, size: Int) -> Int:
        """Advance by at most the available bytes and return the actual count.

        With two bytes left, `consume(5)` returns 2. A negative request returns
        0. This call leaves storage in place. Use `compact_and_fill()` to
        reclaim space and refill.
        """
        var cons_size = max(0, min(size, self.available()))
        self._head += cons_size
        return cons_size

    @inline(.always)
    def unconsume(mut self, size: Int):
        """Move back within the consumed prefix of the current buffer. Keep size
        between zero and the current head. Compaction discards earlier history.
        A debug assertion checks the upper bound.
        """
        debug_assert(size <= self._head, "unconsume exceeds head position")
        self._head -= max(0, min(size, self._head))

    @inline(.always)
    def stream_position(self) -> Int:
        """
        Current logical position in the stream that parser is reading.
        Use for error messages: \"Parse error at byte N\".
        """
        return self._stream_position + self._head

    @inline(.always)
    def buffer_position(self) -> Int:
        """Return the next unread byte offset within the current buffer."""
        return self._head

    @inline(.always)
    def is_eof(self) -> Bool:
        """True when underlying read returned no more data."""
        return self._is_eof

    @inline(.always)
    def capacity(self) -> Int:
        """Return the buffer capacity in bytes."""
        return self._len

    @inline(.always)
    def grow_buffer(mut self, additional: Int, max_capacity: Int) raises:
        """
        Grow buffer by `additional` bytes, not exceeding max_capacity.
        Compacts first to maximize usable space and avoid unnecessary growth.
        Use case: Parser encounters line longer than buffer, needs more space.
        """
        self._compact_from(self._head)
        var new_capacity = self.capacity() + min(
            max(0, additional), max(0, max_capacity) - self.capacity()
        )
        _ = self._resize_internal(new_capacity)

    @inline(.always)
    def resize_buffer(mut self, additional: Int, max_capacity: Int) raises:
        """
        Resize buffer by `additional` bytes, not exceeding max_capacity.
        Does nott compact the buffer before resizing.
        """
        var new_capacity = self.capacity() + min(
            max(0, additional), max(0, max_capacity) - self.capacity()
        )
        _ = self._resize_internal(new_capacity)

    @inline(.always)
    def _initialize_tail(mut self):
        # FileHandle.read requires initialized bytes. Growth preserves [0, end).
        comptime if Self.R.requires_init:
            var raw = self._storage.unsafe_ptr().unsafe_bitcast[
                MaybeUninit[Byte]
            ]()
            var tail = Span(
                unsafe_ptr=raw.unsafe_offset(self._end),
                length=self._len - self._end,
            )
            _ = tail.unsafe_init_with(lambda (i: Int) -> Byte: Byte(0))

    @inline(.always)
    def _prefix(
        self,
    ) -> Span[Byte, type_of(self._storage.unsafe_span()).origin]:
        # Only successful reads extend _end.
        var raw = self._storage.unsafe_ptr().unsafe_bitcast[MaybeUninit[Byte]]()
        return Span(unsafe_ptr=raw, length=self._end).unsafe_assume_init()

    def _after_seek(mut self, offset: Int):
        # The source has moved. No unread byte or EOF flag remains valid.
        self._head = 0
        self._end = 0
        self._stream_position = offset
        self._is_eof = False

    def view(self) -> type_of(self._prefix()):
        """Borrow all currently buffered unread bytes without refilling."""
        return self._prefix()[self._head :]

    def take(mut self, count: Int) -> type_of(self.view()):
        """Consume bytes from the front and borrow the consumed range."""
        var start = self._head
        _ = self.consume(count)
        return self._prefix()[start : self._head]

    def write_to[w: Writer](self, mut writer: w):
        """Write the unread buffer as UTF-8 without consuming it."""
        writer.write_string(StringSpan(unsafe_from_utf8=self.view()))

    @inline(.always)
    def peek(self, amt: Int) -> type_of(self.view()):
        """Borrow up to amt unread bytes without advancing or refilling."""
        return self.view()[: max(0, min(amt, len(self)))]

    @inline(.always)
    def _compact_from(mut self, from_pos: Int = 0):
        """
        Discard bytes [0, from_pos) and shift remaining data to [0, end - from_pos).
        Resets head if it was before from_pos (parser record-boundary use case).
        """
        if from_pos <= 0:
            return
        if from_pos >= self._end:
            self._stream_position += self._end
            self._head = 0
            self._end = 0
            return

        self._stream_position += from_pos
        var remaining = self._end - from_pos
        var ptr = self._storage.unsafe_ptr()
        # Source and destination can overlap inside this single allocation.
        # Pointers, as in C: Mojo accepts one signature per C function in a
        # program. Two into one allocation need the source's origin dropped.
        _ = external_call["memmove", MutPointer[NoneType, MutUntrackedOrigin]](
            ptr,
            ptr.unsafe_offset(from_pos).unsafe_origin_cast[
                MutUntrackedOrigin
            ](),
            remaining,
        )
        if self._head < from_pos:
            self._head = 0
        else:
            self._head -= from_pos
        self._end = remaining

    @inline(.always)
    def _fill_buffer(mut self) raises -> UInt64:
        """Returns the number of bytes read into the buffer. Caller must call `compact_from()` when buffer is full to make room.
        """
        if self._is_eof:
            return 0

        var space = self.capacity() - self._end
        if space == 0:
            return 0

        # The source can only publish progress through successful sink operations.
        var raw = self._storage.unsafe_ptr().unsafe_offset(self._end)
        var span = Span(
            unsafe_ptr=raw.unsafe_bitcast[Destination[Self.R.requires_init]](),
            length=space,
        )
        var sink = _Tail[Self.R.requires_init, span.origin](span, 0)
        self.source.read_into(sink)
        self._end += sink._written
        self._is_eof = sink._written == 0
        return UInt64(sink._written)

    @inline(.never)
    def _probe_terminal_eof(mut self) raises -> Bool:
        """Only for a hard limit where any further byte is a terminal error."""
        if self._is_eof or self.source.exhausted():
            self._is_eof = True
        else:
            # The full buffer must stay intact for the final borrowed view.
            var scratch = Array[Byte, 1](fill=0)
            self._is_eof = read_into_span(self.source, Span(scratch), 1) == 0
        return self._is_eof

    def compact_and_fill(mut self) raises -> UInt64:
        """
        Compact the buffer by discarding consumed bytes and shifting remaining data
        to the start, then fill the buffer with more data from the source.
        Returns the number of bytes read from the source.
        """
        self._compact_from(self._head)
        return self._fill_buffer()

    @inline(.always)
    def _resize_internal(mut self, new_len: Int) -> Bool:
        if new_len <= self._len:
            return False
        var replacement = alloc(Layout[Byte](length=new_len)).into_managed()
        if self._end:
            unsafe_memcpy(
                dest=replacement.unsafe_ptr(),
                src=self._storage.unsafe_ptr(),
                count=self._end,
            )
        self._storage = replacement^
        self._len = new_len
        self._initialize_tail()
        return True

    def __len__(self) -> Int:
        """Count unread buffered bytes, excluding data still in the source."""
        return self._end - self._head

    def __getitem__(self, index: Int) -> Byte:
        """Read a byte relative to the unread head without consuming it."""
        return self.view()[index]

    def __getitem__(self, sl: ContiguousSlice) -> type_of(self.view()):
        """Borrow a contiguous range relative to the unread head."""
        return self.view()[sl]


@inline(.always)
def _trim_trailing_cr(view: Span[Byte, _], end: Int) -> Int:
    """
    Return the exclusive end index for line content, trimming a single trailing \\r.
    Use when the line may end with \\r (e.g. before \\n or at EOF).
    """
    if end > 0 and view[end - 1] == carriage_return:
        return end - 1
    return end


struct LineIterator[R: Readable = _FileReader](Movable):
    """Borrow one line at a time, including blank lines.

    Use `read_line()` for automatic refill and None at EOF. A blank line is an
    empty span. `next_line()` raises EOFError instead. Use
    `next_complete_line()` to detect a split line and manage the refill
    yourself. Finish using the span before advancing.
    """

    var buffer: BufferedReader[Self.R]
    """Input storage backing borrowed line views."""
    var _limit_failed: Bool
    var _growth_enabled: Bool
    var _max_capacity: Int
    var _current_line_number: Int  # Track current line number (1-indexed)
    var _file_position: Int64  # Track byte position in file

    def __init__(
        out self: LineIterator[_FileReader],
        var file: FileHandle,
        capacity: Int = DEFAULT_CAPACITY,
        growth_enabled: Bool = False,
        max_capacity: Int = MAX_CAPACITY,
    ) raises:
        """Read lines from an owned file at its current position."""
        self = type_of(self)(
            _FileReader(file^), capacity, growth_enabled, max_capacity
        )

    def __init__(
        out self,
        var reader: Self.R,
        capacity: Int = DEFAULT_CAPACITY,
        growth_enabled: Bool = False,
        max_capacity: Int = MAX_CAPACITY,
    ) raises:
        """Build a line iterator over a `Readable`. Optionally allow buffer growth for long lines.

        Args:
            reader: Byte source, such as `BytesIO`.
            capacity: Initial buffer size in bytes.
            growth_enabled: If True, buffer can grow up to max_capacity for long lines.
            max_capacity: Maximum buffer size when growth is enabled.
        """
        self.buffer = BufferedReader(reader^, capacity)
        self._limit_failed = False
        self._growth_enabled = growth_enabled
        self._max_capacity = max_capacity
        self._current_line_number = 0
        self._file_position = 0

    def _after_seek(mut self):
        self.buffer._after_seek(0)
        self._limit_failed = False
        self._current_line_number = 0
        self._file_position = 0

    @inline(.always)
    def stream_position(self) -> Int:
        """Logical byte position of next line start (for errors and compaction).
        """
        return self.buffer.stream_position()

    @inline(.always)
    def buffer_position(self) -> Int:
        """Return the next unread byte offset within the current buffer."""
        return self.buffer.buffer_position()

    @inline(.always)
    def get_line_number(self) -> Int:
        """Count returned lines, starting at zero before the first read."""
        return self._current_line_number

    @inline(.always)
    def get_file_position(self) -> Int64:
        """Return the current byte position in the file.

        Returns:
            The byte position corresponding to the start of the current line, or 0 if unknown.
        """
        return self._file_position

    @inline(.always)
    def has_more(self) -> Bool:
        """Report whether bytes remain buffered or the source might supply more.
        Use `read_line()` to determine EOF reliably.
        """
        return len(self.buffer) > 0 or not (
            self.buffer.is_eof() or self.buffer.source.exhausted()
        )

    @inline(.always)
    def next_line(mut self) raises -> type_of(self.buffer.view()):
        """Borrow the next line without its terminator. Raise EOFError at end
        of input.
        """
        if case .some(line) = self.read_line():
            return line
        raise EOFError()

    @inline(.always)
    def _take_buffered_line(mut self, at: Int) -> type_of(self.buffer.view()):
        """Consume through a known LF in the current buffer."""
        self._file_position = Int64(self.buffer.stream_position())
        var end = _trim_trailing_cr(self.buffer.view(), at)
        self._current_line_number += 1
        return self.buffer.take(at + 1)[:end]

    def read_line(mut self) raises -> Optional[type_of(self.buffer.view())]:
        """Refill as needed and borrow a line without its terminator. A blank line
        yields an empty span. Only EOF yields None.
        """
        return self._read_line[False]()

    def _read_line[
        keep_ending: Bool
    ](mut self) raises -> Optional[type_of(self.buffer.view())]:
        """Optionally retain the exact terminator, including a final bare CR."""
        self._file_position = Int64(self.buffer.stream_position())
        var scanned = 0
        while True:
            var view = self.buffer.view()
            var at = memchr(haystack=view[scanned:], chr=new_line)
            if at >= 0:
                comptime if keep_ending:
                    self._current_line_number += 1
                    return self.buffer.take(at + scanned + 1)
                else:
                    return self._take_buffered_line(at + scanned)
            if self.buffer.is_eof():
                if not len(view):
                    return None
                var size = len(view)
                var end = size if keep_ending else _trim_trailing_cr(view, size)
                self._current_line_number += 1
                return self.buffer.take(size)[:end]
            scanned = len(view)
            if scanned == self.buffer.capacity():
                self._handle_line_exceeds_capacity()
            _ = self.buffer.compact_and_fill()

    def _ensure_line_input(mut self) raises LineIteratorError:
        if self.buffer.available() > 0:
            return
        if not self.buffer.is_eof():
            try:
                # A consumed full buffer has no tail space until reset.
                _ = self.buffer.compact_and_fill()
            except:
                raise LineIteratorError.OTHER
        if self.buffer.is_eof():
            raise LineIteratorError.EOF
        if self.buffer.available() == 0:
            raise LineIteratorError.EMPTY_BUFFER

    def next_complete_line(
        mut self,
    ) raises LineIteratorError -> type_of(self.buffer.view()):
        """Borrow a complete line without growing the buffer.

        An empty buffer triggers one refill. A split line stays unconsumed.
        Once EOF is known, a final unterminated line is returned as well.

        Raises:
            LineIteratorError: INCOMPLETE_LINE means retry with `read_line()`
                for automatic refill. EMPTY_BUFFER means a fill produced no
                bytes without known EOF. EOF ends traversal. OTHER indicates
                a failed fill.
        """
        self._ensure_line_input()
        var view = self.buffer.view()
        var newline_at = memchr(haystack=view, chr=new_line)

        if newline_at == -1:
            if self.buffer.is_eof():
                self._file_position = Int64(self.buffer.stream_position())
                self._current_line_number += 1
                var size = len(view)
                var end = _trim_trailing_cr(view, size)
                return self.buffer.take(size)[:end]
            raise LineIteratorError.INCOMPLETE_LINE

        return self._take_buffered_line(newline_at)

    def peek(self, amt: Int) raises -> type_of(self.buffer.view()):
        """
        Peek at the next `amt` bytes in the buffer without consuming them.
        """
        return self.buffer.peek(amt)

    # Does not support buffer growth yet.
    @inline(.always)
    def read_exact(mut self, size: Int) raises -> type_of(self.buffer.view()):
        """
        Read exactly `size` bytes. Refills and compacts the buffer as needed.
        Raises EOFError if the stream ends before `size` bytes are available.
        Returns a span over the buffer; valid only until the next mutating call.
        """
        if size < 0 or size > self.buffer.capacity():
            raise Error("Invalid read size")
        while len(self.buffer) < size:
            if self.buffer.is_eof():
                raise EOFError()
            _ = self.buffer.compact_and_fill()
        return self.buffer.take(size)

    @inline(.always)
    def consume_line_scalar(
        mut self,
    ) raises LineIteratorError -> type_of(self.buffer.view()):
        """Borrow a newline-terminated FASTQ separator starting with +.

        Refill once when empty. A missing + raises OTHER and a split line
        raises INCOMPLETE_LINE. Both leave the input unconsumed.
        """
        self._ensure_line_input()
        var view = self.buffer.view()
        if view[0] != Byte(quality_header):
            raise LineIteratorError.OTHER
        var newline_at = memchr_scalar(haystack=view, chr=new_line)
        if newline_at == -1:
            raise LineIteratorError.INCOMPLETE_LINE

        return self._take_buffered_line(newline_at)

    @inline(.always)
    def _handle_line_exceeds_capacity(mut self) raises:
        """
        Line does not fit in current buffer. Either raise (no growth or at max)
        or grow the buffer so the caller can retry.
        """
        if self._growth_enabled and self.buffer.capacity() < self._max_capacity:
            self.buffer.grow_buffer(
                max(1, self.buffer.capacity()), self._max_capacity
            )
            return
        # The probe can consume one excess byte. Retrying must never
        # reinterpret the buffered prefix as a complete final line.
        if not self._limit_failed and self.buffer.capacity() > 0:
            self._limit_failed = True
            if self.buffer._probe_terminal_eof():
                self._limit_failed = False
                return
        raise Error(
            buffer_capacity_error(
                self.buffer.capacity(),
                self._max_capacity,
                at_max=(
                    self._max_capacity > 0
                    and self.buffer.capacity() >= self._max_capacity
                ),
            )
        )

    @inline(.always)
    def __iter__(mut self) -> _LineIteratorIter[Self.R, origin_of(self)]:
        """Iterate over borrowed lines. Use read_line() to handle read errors
        directly.
        """
        return _LineIteratorIter(Pointer(to=self))


@fieldwise_init
struct _LineIteratorIter[R: Readable, o: MutOrigin](Movable):
    var src: Pointer[LineIterator[Self.R], Self.o]

    def __next__(
        mut self,
    ) raises StopIteration -> type_of(self.src[].buffer.view()):
        """Yield borrowed lines until EOF or a reported read failure. Use
        `read_line()` to propagate errors.
        """
        try:
            if case .some(line) = self.src[].read_line():
                return line
        except err:
            _report_diagnostic(err)
        raise StopIteration()
