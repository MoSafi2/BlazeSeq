from std.ffi import external_call
from std.memory import MaybeUninit
from std.memory.alloc import alloc, Layout, ManagedAllocation
from std.memory.alloc import unsafe_alloc
from std.memory import unsafe_memcpy, Pointer
from std.pathlib import Path
from std.utils import StaticTuple
from std.builtin.builtin_slice import ContiguousSlice
from std.collections.string import StringSpan, String
from blazeseq.io.readers import Reader, Destination, _Tail
from blazeseq.io.writers import (
    WriterBackend,
    FileWriter,
    MemoryWriter,
    GZWriter,
)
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
@doc_hidden
struct LineIteratorError(
    Copyable,
    Deinitable,
    Equatable,
    Movable,
    TrivialRegisterPassable,
    Writable,
):
    """Error type used by `LineIterator.next_complete_line()` to signal conditions without raising.

    Values: `EOF` (no more input), `INCOMPLETE_LINE` (no newline in buffer yet),
    `BUFFER_TOO_SMALL` (line exceeds buffer), `OTHER`. Parser uses these to decide
    whether to refill buffer or grow before retrying.
    """

    var value: Int8
    comptime EOF = Self(0)
    comptime INCOMPLETE_LINE = Self(1)
    comptime BUFFER_TOO_SMALL = Self(2)
    comptime OTHER = Self(3)
    comptime EMPTY_BUFFER = Self(4)
    comptime SUCCESS = Self(5)

    def __eq__(self, other: Self) -> Bool:
        return self.value == other.value

    def write_to(self, mut writer: Some[Writer]):
        var msg: String
        if self.value == 0:
            msg = "LineIteratorError: EOF"
        elif self.value == 1:
            msg = "LineIteratorError: INCOMPLETE_LINE"
        elif self.value == 2:
            msg = "LineIteratorError: BUFFER_TOO_SMALL"
        elif self.value == 3:
            msg = "LineIteratorError: OTHER"
        else:
            msg = "LineIteratorError: " + String(self.value)
        writer.write(msg)


@fieldwise_init
struct EOFError(TrivialRegisterPassable, Writable):
    """Raised when no more input is available (end of file or stream).

    `FastqParser` and `LineIterator` raise `EOFError` when `next_view()/next_record()`
    or `next_line()` is called and there is no more data. Iterators catch it
    and raise StopIteration instead.
    """

    def write_to(self, mut writer: Some[Writer]):
        writer.write(EOF)


struct BufferedReader[R: Reader](Deinitable, Movable, Sized, Writable):
    """
        Buffered reader over a Reader. Fills an internal buffer and exposes
        `view()`, `consume()`, `stream_position()`, etc. Used by `LineIterator` and
        thus by FastqParser. Supports buffer growth for long lines when
        enabled in LineIterator.

        Unsafe, low-level building block: callers must uphold preconditions.
        Misuse (e.g. capacity <= 0, out-of-bounds index, or reading past EOF)
        can lead to undefined behavior.
    o"""

    var source: Self.R
    var _storage: ManagedAllocation[Byte]
    var _len: Int  # Buffer capacity
    var _head: Int
    var _end: Int
    var _is_eof: Bool
    var _stream_position: Int  # Bytes consumed/discarded from stream so far

    def __init__(
        out self, var reader: Self.R, capacity: Int = DEFAULT_CAPACITY
    ) raises:
        """Wrap a Reader with a buffer of given capacity. Reads once to fill buffer.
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
        """
        Advance read position by `size`. Must not exceed `available()`.
        Does not compact; caller must call `compact_from()` when needed.
        """
        var cons_size = max(0, min(size, self.available()))
        self._head += cons_size
        return cons_size

    @inline(.always)
    def unconsume(mut self, size: Int):
        """
        Unconsume `size` bytes. `_head` tracks position relative to compacted data;
        must not unconsume past the start (size <= _head). Use debug build with
        ASSERT=all to catch violations.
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
        """Current read offset in the buffer (for parser `compact_from`)."""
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
    def view(self) -> Span[Byte, type_of(self._storage.unsafe_span()).origin]:
        """Borrow only the initialized, unread prefix."""
        var raw = self._storage.unsafe_ptr().unsafe_bitcast[MaybeUninit[Byte]]()
        return Span(
            unsafe_ptr=raw.unsafe_offset(self._head), length=len(self)
        ).unsafe_assume_init()

    def write_to[w: Writer](self, mut writer: w):
        writer.write_string(StringSpan(unsafe_from_utf8=self.view()))

    @inline(.always)
    def peek(self, amt: Int) -> type_of(self.view()):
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
        _ = external_call["memmove", Int](Int(ptr), Int(ptr.unsafe_offset(from_pos)), remaining)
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
        return self._end - self._head

    def __getitem__(self, index: Int) -> Byte:
        return self.view()[index]

    def __getitem__(self, sl: ContiguousSlice) -> type_of(self.view()):
        return self.view()[sl]


struct BufferedWriter[W: WriterBackend](Deinitable, Movable, Writer):
    """Buffered writer for efficient byte writing.

    Works with any `WriterBackend` (`FileWriter`, `MemoryWriter`, `GZWriter`).
    Maintains an internal buffer and flushes automatically when full or on explicit `flush()` call.
    """

    var writer: Self.W
    var _ptr: Pointer[Byte, origin=MutUntrackedOrigin]
    var _len: Int  # Buffer capacity
    var _pos: Int  # Current write position in buffer
    var _bytes_written: Int  # Total bytes written

    def __init__(
        out self, var writer: Self.W, capacity: Int = DEFAULT_CAPACITY
    ) raises:
        """Initialize BufferedWriter with a Writer backend.

        Args:
            writer: Writer backend (`FileWriter`, `MemoryWriter`, or `GZWriter`).
            capacity: Size of the write buffer in bytes.

        Raises:
            Error: If capacity is invalid.
        """
        if capacity <= 0:
            raise Error(
                "Can't have BufferedWriter with the following capacity: ",
                capacity,
                " Bytes",
            )
        self.writer = writer^
        self._ptr = unsafe_alloc[Byte](capacity)
        self._len = capacity
        self._pos = 0
        self._bytes_written = 0

    @inline(.always)
    def capacity(self) -> Int:
        """Return the buffer capacity."""
        return self._len

    @inline(.always)
    def available_space(self) -> Int:
        """Return available space in buffer."""
        return self._len - self._pos

    @inline(.always)
    def bytes_written(self) -> Int:
        """Return total bytes written to file."""
        return self._bytes_written

    @inline(.always)
    def write_bytes(mut self, data: Span[Byte, _]) raises:
        """Write bytes from a Span to the buffer, flushing if needed.

        This is the primary entry point; it supports views like List slices
        and other contiguous byte buffers without copying.
        """
        if len(data) == 0:
            return
        self._write_bytes_impl(data)

    @inline(.always)
    def write_bytes(mut self, data: List[Byte]) raises:
        """Write bytes from a List to the buffer, flushing if needed.

        Kept for backward compatibility; forwards to the Span overload.

        Raises:
            Error: If writing fails.
        """
        if len(data) == 0:
            return
        self._write_bytes_impl(data[:])

    @inline(.always)
    def write_string(mut self, string: StringSpan):
        """Write a StringSpan to this Writer. Required by the builtin `Writer` trait.
        """
        try:
            var bytes_span = string.as_bytes()
            var lst = List[Byte](capacity=len(bytes_span))
            lst.extend(bytes_span)
            self._write_bytes_impl(lst[:])
        except:
            pass  # Writer trait does not allow raises; use write_bytes() to handle errors

    def write[*Ts: Writable](mut self, *args: *Ts):
        """Write a sequence of Writable arguments. Required by the builtin `Writer` trait.
        """

        comptime for i in range(args.__len__()):
            args[i].write_to(self)

    @inline(.always)
    def flush(mut self) raises:
        """Flush the buffer to disk.

        Ensures all buffered data is written to the file.
        """
        self._flush_buffer()

    @inline(.always)
    def _flush_buffer(mut self) raises:
        """Internal method to flush buffer to writer backend."""
        if self._pos > 0:
            var span = Span[Byte, MutUntrackedOrigin](
                unsafe_ptr=self._ptr, length=self._pos
            )
            var written = self.writer.write_from_buffer(span, self._pos, 0)
            self._bytes_written += Int(written)
            self._pos = 0

    @inline(.always)
    def _write_bytes_impl(mut self, data: Span[Byte, _]) raises:
        """Write bytes from a Span to the buffer, flushing if needed.

        Args:
            data: Span of bytes to write.

        Raises:
            Error: If writing fails.
        """

        var remaining = len(data)
        var offset = 0

        while remaining > 0:
            var space = self.available_space()
            if space == 0:
                self._flush_buffer()
                space = self.available_space()
            var to_write = min(remaining, space)
            unsafe_memcpy(
                dest=self._ptr.unsafe_offset(self._pos),
                src=data.unsafe_ptr().unsafe_offset(offset),
                count=to_write,
            )
            self._pos += to_write
            offset += to_write
            remaining -= to_write

    def __deinit__(deinit self):
        """Destructor: flush buffer."""
        try:
            self._flush_buffer()
        except:
            pass
        self._ptr.unsafe_free()


@doc_hidden
def buffered_writer_for_file(
    path: Path, capacity: Int = DEFAULT_CAPACITY
) raises -> BufferedWriter[FileWriter]:
    """Create BufferedWriter for a file."""
    return BufferedWriter[FileWriter](FileWriter(path), capacity)


@doc_hidden
def buffered_writer_for_memory(
    capacity: Int = DEFAULT_CAPACITY,
) raises -> BufferedWriter[MemoryWriter]:
    """Create BufferedWriter for memory."""
    return BufferedWriter[MemoryWriter](MemoryWriter(), capacity)


@doc_hidden
def buffered_writer_for_gzip(
    filename: String, capacity: Int = DEFAULT_CAPACITY
) raises -> BufferedWriter[GZWriter]:
    """Create BufferedWriter for a gzipped file."""
    return BufferedWriter[GZWriter](GZWriter(filename), capacity)


@inline(.always)
def _trim_trailing_cr(view: Span[Byte, MutUntrackedOrigin], end: Int) -> Int:
    """
    Return the exclusive end index for line content, trimming a single trailing \\r.
    Use when the line may end with \\r (e.g. before \\n or at EOF).
    """
    if end > 0 and view[end - 1] == carriage_return:
        return end - 1
    return end


struct LineIterator[R: Reader](Iterable, Movable):
    """
    Iterates over newline-separated lines from a `BufferedReader`.
    Owns the buffer; parsers hold `LineIterator` and use `next_line`.

    Supports the Mojo Iterator protocol: `for line in line_iterator` works.
    Each `line` is a `Span[Byte, MutUntrackedOrigin]` invalidated by the
    next iteration or any buffer mutation (same contract as `next_line()`).
    """

    # Iterator type alias for `for line in LineIterator` loops.
    # Only the origin matters for the iterator; we do not need to
    # parameterize over mutability here, which avoids parameter
    # inference depending on another parameter.
    comptime IteratorType[origin: Origin] = _LineIteratorIter[Self.R, origin]

    var buffer: BufferedReader[Self.R]
    var _growth_enabled: Bool
    var _max_capacity: Int
    var _current_line_number: Int  # Track current line number (1-indexed)
    var _file_position: Int64  # Track byte position in file

    def __init__(
        out self,
        var reader: Self.R,
        capacity: Int = DEFAULT_CAPACITY,
        growth_enabled: Bool = False,
        max_capacity: Int = MAX_CAPACITY,
    ) raises:
        """Build a line iterator over a `Reader`. Optionally allow buffer growth for long lines.

        Args:
            reader: Source (e.g. `FileReader`, `MemoryReader`).
            capacity: Initial buffer size in bytes.
            growth_enabled: If True, buffer can grow up to max_capacity for long lines.
            max_capacity: Maximum buffer size when growth is enabled.
        """
        self.buffer = BufferedReader(reader^, capacity)
        self._growth_enabled = growth_enabled
        self._max_capacity = max_capacity
        self._current_line_number = 0
        self._file_position = 0

    @inline(.always)
    def stream_position(self) -> Int:
        """Logical byte position of next line start (for errors and compaction).
        """
        return self.buffer.stream_position()

    @inline(.always)
    def buffer_position(self) -> Int:
        """Current read offset in the buffer (for parser `compact_from`)."""
        return self.buffer.buffer_position()

    @inline(.always)
    def get_line_number(self) -> Int:
        """Return the current line number (1-indexed).

        Returns:
            The line number of the last line returned by `next_line()`, or 0 if no lines have been read yet.
        """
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
        """True if there is at least one more line (data in buffer or more can be read).
        """
        return self.buffer.available() > 0 or not self.buffer.is_eof()

    @inline(.always)
    def next_line(mut self) raises -> Span[Byte, MutUntrackedOrigin]:
        """
        Next line as span excluding newline (and trimming trailing \\r). None at EOF.
        Invalidated by next `next_line()` or any buffer mutation.
        """
        # Update file position before reading line
        self._file_position = Int64(self.buffer.stream_position())

        while True:
            if self.buffer.available() == 0:
                if self.buffer.is_eof():
                    raise EOFError()

                self.buffer._compact_from(self.buffer.buffer_position())
            _ = self.buffer._fill_buffer()
            if self.buffer.available() == 0:
                raise EOFError()

            var view = self.buffer.view()
            var newline_at = memchr(haystack=view, chr=new_line)
            if newline_at >= 0:
                var end = _trim_trailing_cr(view, newline_at)
                var span = view[0:end]
                _ = self.buffer.consume(newline_at + 1)
                # Increment line number after successfully reading a line
                self._current_line_number += 1
                return span

            if self.buffer.is_eof():
                var result = self._handle_eof_line(view)
                # Increment line number for EOF line
                self._current_line_number += 1
                return result

            if len(view) >= self.buffer.capacity():
                self._handle_line_exceeds_capacity()
                continue

            self.buffer._compact_from(self.buffer.buffer_position())

    @inline(.always)
    def next_complete_line(
        mut self,
    ) raises LineIteratorError -> Span[Byte, MutUntrackedOrigin]:
        """
        Return the next line only if a complete line (ending with newline) is in
        the current buffer. Does not compact. When the buffer is empty, refills
        once to distinguish EOF from EMPTY_BUFFER.
        If no newline is found, raise LineIteratorError.INCOMPLETE_LINE and do not consume;
        if the buffer is empty after a refill, raise LineIteratorError.EMPTY_BUFFER.
        Caller can fall back to `next_line()` to refill. Invalidated by next
        `next_line` or any buffer grow/compact/resize.
        """
        if self.buffer.available() == 0:
            if self.buffer.is_eof():
                raise LineIteratorError.EOF
            try:
                _ = self.buffer._fill_buffer()
            except err:
                raise LineIteratorError.OTHER
            if self.buffer.available() == 0:
                if self.buffer.is_eof():
                    raise LineIteratorError.EOF
                raise LineIteratorError.EMPTY_BUFFER

        var view = self.buffer.view()
        var newline_at = memchr(haystack=view, chr=new_line)

        if newline_at == -1:
            if self.buffer.is_eof():
                self._current_line_number += 1
                return self._handle_eof_line(view)
            raise LineIteratorError.INCOMPLETE_LINE

        var end = _trim_trailing_cr(view, newline_at)
        var span = view[0:end]
        _ = self.buffer.consume(newline_at + 1)
        self._current_line_number += 1
        return span

    def peek(self, amt: Int) raises -> Span[Byte, MutUntrackedOrigin]:
        """
        Peek at the next `amt` bytes in the buffer without consuming them.
        """
        return self.buffer.peek(amt)

    # Does not support buffer growth yet.
    @inline(.always)
    def read_exact(
        mut self, size: Int
    ) raises -> Span[Byte, MutUntrackedOrigin]:
        """
        Read exactly `size` bytes. Refills and compacts the buffer as needed.
        Raises EOFError if the stream ends before `size` bytes are available.
        Returns a span over the buffer; valid only until the next mutating call.
        """
        if size == 0:
            return self.buffer.view()[0:0]

        if self.buffer.available() < size:
            if self.buffer.is_eof():
                raise EOFError()
            if self.buffer.available() >= self.buffer.capacity():
                self.buffer._compact_from(self.buffer.buffer_position())
            _ = self.buffer._fill_buffer()
        var result = self.buffer.view()[0:size]
        _ = self.buffer.consume(size)
        return result

    @inline(.always)
    def consume_line_scalar(
        mut self,
    ) raises LineIteratorError -> Span[Byte, MutUntrackedOrigin]:
        """
        Consume the next line (plus line) using scalar memchr to find newline.
        Validates line starts with '+'. Does not refill; raises INCOMPLETE_LINE if
        newline not in current buffer. Raises OTHER if line does not start with '+'.
        """
        if self.buffer.available() == 0:
            if self.buffer.is_eof():
                raise LineIteratorError.EOF
            try:
                _ = self.buffer._fill_buffer()
            except err:
                raise LineIteratorError.OTHER
            if self.buffer.available() == 0:
                if self.buffer.is_eof():
                    raise LineIteratorError.EOF
                else:
                    raise LineIteratorError.INCOMPLETE_LINE

        var view = self.buffer.view()
        var newline_at = memchr_scalar(haystack=view, chr=new_line)
        if newline_at == -1:
            raise LineIteratorError.INCOMPLETE_LINE

        var end = _trim_trailing_cr(view, newline_at)
        var span = view[0:end]
        _ = self.buffer.consume(newline_at + 1)
        self._current_line_number += 1
        return span

    @inline(.always)
    def _handle_line_exceeds_capacity(mut self) raises:
        """
        Line does not fit in current buffer. Either raise (no growth or at max)
        or grow the buffer so the caller can retry.
        """
        # Buffer growth disabled until more stable; always raise.
        # if not self._growth_enabled:
        #     raise Error(buffer_capacity_error(self.buffer.capacity()))
        # if self.buffer.capacity() >= self._max_capacity:
        #     raise Error(buffer_capacity_error(self.buffer.capacity(),self._max_capacity,at_max=True))
        # var current_cap = self.buffer.capacity()
        # var growth_amount = min(current_cap, self._max_capacity - current_cap)
        # self.buffer.grow_buffer(growth_amount, self._max_capacity)
        # _ = self.buffer._fill_buffer()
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
    def _handle_eof_line(
        mut self, view: Span[Byte, MutUntrackedOrigin]
    ) raises LineIteratorError -> Span[Byte, MutUntrackedOrigin]:
        """
        Handle EOF case: return remaining data with trailing \\r trimmed, or None if no data.
        Assumes buffer.is_eof() is True when called.
        """
        if len(view) > 0:
            var end = _trim_trailing_cr(view, len(view))
            var span = view[0:end]
            _ = self.buffer.consume(len(view))
            return span
        raise LineIteratorError.EOF

    def __iter__(
        ref self,
    ) -> _LineIteratorIter[Self.R, origin_of(self)]:
        """Return an iterator for use in `for line in self`."""
        return _LineIteratorIter[Self.R, origin_of(self)](Pointer(to=self))


# ---------------------------------------------------------------------------
# Iterator adapter for LineIterator so that ``for line in line_iter`` works.
# ---------------------------------------------------------------------------


struct _LineIteratorIter[R: Reader, origin: Origin](Iterator):
    """Iterator over lines; yields Span[Byte, MutUntrackedOrigin] per line."""

    comptime Element = Span[Byte, MutUntrackedOrigin]

    var _src: Pointer[LineIterator[Self.R], Self.origin]

    def __init__(
        out self,
        src: Pointer[LineIterator[Self.R], Self.origin],
    ):
        self._src = src

    def __has_next__(self) -> Bool:
        return self._src[].has_more()

    def __next__(mut self) raises StopIteration -> Self.Element:
        var mut_ptr = rebind[Pointer[LineIterator[Self.R], MutUntrackedOrigin]](
            self._src
        )
        try:
            var opt = mut_ptr[].next_line()
            if not opt:
                raise StopIteration()
            return opt
        except err:
            if String(err) == String(EOFError()):
                raise StopIteration()
            else:
                print(String(err))
                raise StopIteration()
