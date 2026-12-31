"""Sequential BGZF decompression with independent, verified gzip members."""

from std.memory import OwnedPointer
from ._pool import (
    _Pool,
    _Task,
    _Handle,
    _field_slots,
    _input_available,
    _retire_input,
    _submit,
    _wait,
)
from blazeseq.io.buffered import BufferedReader
from .bgzf_backend import BgzfBackend, _Decoder
from .parallel import seekable
from blazeseq.io.readers import (
    ByteSink,
    _FileReader,
    Readable,
    Tellable,
    Seekable,
    _can_prefetch,
    _can_seek,
    _can_tell,
)

comptime _LIMIT = 65536
comptime _GROUP_BYTES = 2 * _LIMIT
comptime _GROUP_MEMBERS = 64
comptime _PARALLEL_QUERY_BYTES = 2 * _GROUP_BYTES


def _u16(data: Span[Byte, _], i: Int) -> Int:
    return Int(UInt16.from_bytes[endian=.little]([data[i], data[i + 1]]))


def _block_size(header: Span[Byte, _]) raises -> Int:
    # Search by subfield ID. BC need not be the first extra subfield.
    var size = 0
    var i = 12
    while i < len(header):
        if len(header) - i < 4:
            raise Error("Truncated extra subfield")
        var n = _u16(header, i + 2)
        if n > len(header) - i - 4:
            raise Error("Invalid extra subfield length")
        if header[i] == 66 and header[i + 1] == 67:
            if n != 2 or size != 0:
                raise Error("Invalid BC subfield")
            size = _u16(header, i + 4) + 1
        i += 4 + n
    # At least two DEFLATE bytes and an eight-byte trailer must remain.
    if size < len(header) + 10:
        raise Error("Missing BC or invalid BGZF block size")
    return size


struct VirtualOffset(Equatable, ImplicitlyCopyable):
    """Identify a byte in BGZF output by compressed member address and offset
    within the decoded member.

    The upper 48 bits locate the compressed member and the lower 16 select a
    decoded byte. Save the complete result of `tell()` for `seek()`. Saving
    only the member address loses the position of rows that start inside a
    block.
    """

    var packed: UInt64
    """Raw BAI/CSI representation."""

    def __init__(out self, packed: UInt64):
        """Wrap a packed index offset."""
        self.packed = packed

    def __init__(out self, compressed: Int, within: Int) raises:
        """Combine a 48-bit compressed byte address and a 16-bit offset into the
        decoded member. Out-of-range components raise.
        """
        if (
            compressed < 0
            or compressed >= 1 << 48
            or within < 0
            or within >= 65536
        ):
            raise Error("Invalid BGZF virtual offset")
        self.packed = (UInt64(compressed) << 16) | UInt64(within)

    def compressed(self) -> Int:
        """Return the compressed member address."""
        return Int(self.packed >> 16)

    def within(self) -> Int:
        """Return the uncompressed position within the member."""
        return Int(self.packed & 65535)

    def __eq__(self, other: Self) -> Bool:
        """Compare packed offsets."""
        return self.packed == other.packed


def _ensure[R: Readable](mut src: BufferedReader[R], n: Int) raises:
    while len(src) < n:
        if src.is_eof():
            raise Error("Truncated BGZF member")
        _ = src.compact_and_fill()


def _frame[R: Readable](mut src: BufferedReader[R]) raises -> Tuple[Int, Int]:
    # Leave the frame buffered until the caller accepts it.
    if not len(src) and not src.is_eof():
        _ = src.compact_and_fill()
    if not len(src):
        return 0, 0
    _ensure(src, 12)
    var prefix = src.peek(12)
    if prefix[0] != 31 or prefix[1] != 139 or prefix[2] != 8 or prefix[3] != 4:
        raise Error("Expected BGZF gzip header with FEXTRA")
    var end = 12 + _u16(prefix, 10)
    if end > _LIMIT - 10:
        raise Error("Oversized BGZF header")
    _ensure(src, end)
    var size = _block_size(src.peek(end))
    _ensure(src, size)
    var block = src.peek(size)
    var n = _u16(block, size - 4) + (_u16(block, size - 2) << 16)
    if n > _LIMIT:
        raise Error("Oversized BGZF ISIZE")
    return size, n


struct _Group(_Task):
    var decoder: _Decoder
    var data: List[Byte]
    var frames: List[Tuple[Int, Int]]
    var blocks: List[List[Byte]]
    var valid: Int
    var error: String
    var terminal: Bool

    def __init__(out self, backend: BgzfBackend) raises:
        self.decoder = _Decoder(backend)
        self.data = List[Byte](capacity=_GROUP_BYTES)
        self.frames = List[Tuple[Int, Int]]()
        self.blocks = List[List[Byte]]()
        self.valid = 0
        self.error = String()
        self.terminal = False

    def fill[
        R: Readable
    ](mut self, mut src: BufferedReader[R], mut budget: Int):
        self.frames.clear()
        self.terminal = False
        self.error = String()
        self.data.clear()
        self.valid = 0
        # Bound output as well as compressed bytes for highly compressible
        # input. The first frame beyond the budget stays in the source.
        try:
            while (
                budget > 0
                and len(self.frames) < _GROUP_MEMBERS
                and len(self.data) < _GROUP_BYTES
            ):
                var size, n = _frame(src)
                if not size:
                    self.terminal = True
                    break
                if len(self.data) + size > _GROUP_BYTES:
                    break
                self.frames.append((size, n))
                self.data.extend(src.take(size))
                budget -= size
        except e:
            self.terminal = True
            self.error = String(t"BGZF input failure: {e}")

    def run(mut self):
        var pos = 0
        try:
            for i in range(len(self.frames)):
                var size, n = self.frames[i]
                if i == len(self.blocks):
                    self.blocks.append(List[Byte]())
                # Keep capacity on reuse. Both decoders require one spare
                # byte in the caller's span, including for an empty member.
                # Replace a short allocation to avoid geometrically
                # growing a recycled list beyond the BGZF upper bound.
                if self.blocks[i].capacity() < _LIMIT + 1:
                    self.blocks[i] = List[Byte](length=_LIMIT + 1, fill=0)
                elif len(self.blocks[i]) <= n:
                    self.blocks[i].resize(n + 1, 0)
                self.decoder.decode(
                    Span(self.data)[pos : pos + size], Span(self.blocks[i]), n
                )
                pos += size
                self.valid += 1
        except e:
            # An inflate error precedes any framing failure at the tail.
            self.error = String(e)
            self.terminal = True


struct _Stream[R: Readable](Movable):
    # Stable address across moves of the reader. Only the feeder accesses
    # input between launch and join. Group ownership passes under pool.mutex.
    var input: BufferedReader[Self.R]
    var groups: List[_Group]
    var budget: Int
    var pool: _Handle

    def __init__(out self, var source: Self.R, pool: _Handle) raises:
        self.input = BufferedReader(source^, _GROUP_BYTES)
        self.groups = List[_Group]()
        self.pool = pool
        self.budget = Int.max


def _feed[R: Readable](stream: Pointer[_Stream[R], MutUntrackedOrigin]) -> Int:
    var p = stream[].pool
    var width = len(stream[].groups)
    var i = 0
    var budget = stream[].budget
    while _input_available(p, width):
        # The caller retires the final group only when requesting more
        # input. A seek or close cancels this wait like normal backpressure.
        if budget <= 0:
            if not _input_available(p, 1):
                return 0
            budget = Int.max
        ref group = stream[].groups.unsafe_ptr().unsafe_offset(i)[]
        group.fill(stream[].input, budget)
        var terminal = group.terminal
        _submit(p, i, group, True)
        if terminal:
            return 0
        i = (i + 1) % width
    return 0


trait _BgzfSource(Readable, Tellable):
    """A refill publishes bytes from one member, allowing read-ahead correction.
    """

    def _hint_range(mut self, start: VirtualOffset, end: VirtualOffset):
        ...

    def _batch_member(mut self, mut data: List[Byte]) raises -> Bool:
        ...

    def _executor(mut self) -> _Handle:
        ...

    def _close(mut self):
        ...

    def _batch_prefetch(self) -> Bool:
        ...

    def _tell(self, unread: Int) -> VirtualOffset:
        ...

    def _after_header(self, unread: Int) -> VirtualOffset:
        # Preserve the member-end spelling before SAM lookahead advances.
        # A full 64 KiB member can only use the next member's address.
        var last = self._tell(unread + 1)
        if last.within() == 65535:
            return self._tell(unread)
        return VirtualOffset(last.packed + 1)

    def _prepare_chunk(mut self, end: UInt64) raises:
        ...

    def backend(self) -> BgzfBackend:
        ...

    def workers(self) -> Int:
        ...

    def missing_eof_marker(self) -> Bool:
        ...


comptime _positioned[R: Readable] = conforms_to(R, _BgzfSource) and _can_tell[
    R, VirtualOffset
]
comptime _indexed[R: Readable] = _positioned[R] and _can_seek[R, VirtualOffset]


def _group_count(workers: Int) -> Int:
    return 2 * (workers - 1)


struct BgzfDecoder[R: Readable = _FileReader](
    Seekable where _can_seek[R, Int], _BgzfSource
):
    """Feed a byte reader containing BGZF members. A short read is not EOF.

    Returns bytes from at most one nonempty member per call. This ensures a
    corrupt later block cannot mask valid bytes from a preceding block.
    For P > 1, seekable files and memory use one feeder, P-1 pool workers
    and the caller. At most 2(P-1) groups of up to 128 KiB compressed and
    64 members are in flight. Other sources are read on demand.

    For a seekable source, save `reader.tell()` before reading and pass
    that VirtualOffset back to `reader.seek()` to repeat the read. Check
    `missing_eof_marker()` after exhausting the stream and before seeking.
    """

    comptime Position = VirtualOffset
    """Virtual offset combining the compressed block location and the offset
    within its decompressed data.
    """
    comptime requires_init = False
    """BGZF fills uninitialized destinations."""
    var _stream: OwnedPointer[_Stream[Self.R]]
    var _decoder: _Decoder
    var _out: List[Byte]
    var _workers: Int
    var _pool: _Pool
    var _group: Int
    var _frame_index: Int
    var _prefetch: Bool
    var _serial_until: Int
    var _next_block: Int
    var _block: Int
    var _pos: Int
    var _end: Int
    var _finished: Bool
    var _failed: Bool
    var _last_empty: Bool
    var _expect_member: Bool

    def __init__(
        out self: BgzfDecoder[_FileReader],
        var file: FileHandle,
        *,
        backend: BgzfBackend = .auto,
        workers: Int = 1,
    ) raises:
        """Take ownership of a file positioned at a BGZF block boundary."""
        self = type_of(self)(
            _FileReader(file^), backend=backend, workers=workers
        )

    def __init__(
        out self,
        var source: Self.R,
        *,
        backend: BgzfBackend = .auto,
        workers: Int = 1,
    ) raises:
        """Wrap a source of compressed BGZF members.

        Args:
            source: Byte reader containing complete BGZF members.
            backend: Decoder choice. Automatic selection prefers libdeflate.
            workers: Caller plus compute workers (1 to 64). Parallel I/O
                uses one additional thread.

        Raises:
            If the requested decoder cannot be initialized.
        """
        if workers < 1 or workers > 64:
            raise Error("Expected 1 to 64 BGZF workers")
        self._workers = workers
        self._serial_until = 0
        self._next_block = 0
        comptime if Self.R == _FileReader:
            self._prefetch = seekable(rebind[_FileReader](source).handle)
            if self._prefetch:
                self._next_block = rebind[_FileReader](source).tell()
        else:
            self._prefetch = _can_prefetch(source)
            comptime if _can_tell[Self.R, Int]:
                self._next_block = rebind[Int](source.tell())
        _ = VirtualOffset(self._next_block, 0)
        self._expect_member = True
        self._group = 0
        self._frame_index = 0
        self._decoder = _Decoder(backend)
        # Group IDs precede the decoded field slots in the shared queue.
        var capacity = 0
        if self._prefetch and workers > 1:
            capacity = _group_count(workers) + _field_slots(workers)
        self._pool = _Pool(capacity, 1)
        self._stream = OwnedPointer(_Stream(source^, self._pool._ptr()))
        # One spare byte lets zlib finish the trailer even at maximum ISIZE.
        self._out = List[Byte](length=_LIMIT + 1, fill=0)
        self._block = 0
        self._pos = 0
        self._end = 0
        self._finished = False
        self._failed = False
        self._last_empty = False

    def workers(self) -> Int:
        """Return the compute budget including the caller."""
        return self._workers

    def backend(self) -> BgzfBackend:
        """Report the resolved BGZF decoder.

        Returns:
            The active libdeflate or zlib backend.
        """
        return self._decoder.backend()

    def _tell(self, unread: Int) -> VirtualOffset:
        # A read publishes at most one member. Between BAM records, bytes
        # left by the last refill can only belong to this member.
        var pos = self._pos - unread
        if pos == self._end:
            return VirtualOffset(UInt64(self._next_block) << 16)
        return VirtualOffset((UInt64(self._block) << 16) | UInt64(pos))

    def tell(self) -> VirtualOffset:
        """Return the virtual offset of the next byte."""
        return self._tell(0)

    def seek(
        mut self, position: VirtualOffset
    ) raises where _can_seek[Self.R, Int]:
        """Seek to a saved virtual offset from this file or memory source. This
        discards read-ahead and resets prior EOF state.
        """
        var addr = position.compressed()
        self._failed = True
        self._close()
        self._stream[].input.source.seek(rebind[Self.R.Position](addr))
        self._stream[].input._after_seek(addr)
        self._serial_until = 0
        self._stream[].budget = Int.max
        self._next_block = addr
        self._expect_member = addr == 0
        self._group = 0
        self._frame_index = 0
        self._finished = False
        self._last_empty = False
        self._pos = 0
        self._end = 0
        if position.within() != 0:
            if not self._serial():
                raise Error("Truncated BGZF member")
            if position.within() > self._end:
                raise Error("BGZF offset beyond member")
            self._pos = position.within()
        self._failed = False

    def _hint_range(mut self, start: VirtualOffset, end: VirtualOffset):
        # Called immediately after seek, which may have decoded the first
        # member. Include the end member only for a nonzero inner offset.
        var limit = end.compressed() + Int(end.within() != 0)
        if end.compressed() - start.compressed() < _PARALLEL_QUERY_BYTES:
            self._serial_until = limit
        else:
            self._stream[].budget = limit - self._next_block

    def exhausted(self) -> Bool:
        """Return whether the source has reached clean EOF."""
        return self._finished

    def missing_eof_marker(self) -> Bool:
        """Report clean exhaustion without a terminal empty BGZF member. Check
        after reading to EOF. False earlier cannot confirm a terminator. Decode
        errors propagate separately.
        """
        return self._finished and not self._last_empty

    def _serial(mut self) raises -> Bool:
        var size, n = _frame(self._stream[].input)
        if not size:
            return False
        if self._out.capacity() < _LIMIT + 1:
            self._out = List[Byte](length=_LIMIT + 1, fill=0)
        else:
            self._out.resize(_LIMIT + 1, 0)
        self._decoder.decode(
            self._stream[].input.take(size), Span(self._out), n
        )
        self._publish(size, n)
        return True

    def _publish(mut self, size: Int, n: Int):
        self._expect_member = False
        # Empty members advance tell() but supply no bytes. Preserve the
        # last data position for an unterminated SAM row read through EOF.
        if n:
            self._block = self._next_block
            self._pos = 0
            self._end = n
        self._next_block += size
        self._last_empty = n == 0

    def _executor(mut self) -> _Handle:
        return self._pool._ptr()

    def _batch_prefetch(self) -> Bool:
        return self._prefetch

    def _start(mut self) raises:
        while len(self._stream[].groups) < _group_count(self._workers):
            self._stream[].groups.append(_Group(self.backend()))
        self._pool.start(self._workers)
        self._pool.start_feeder(
            _feed[Self.R],
            Pointer(to=self._stream[]).unsafe_origin_cast[MutUntrackedOrigin](),
        )

    def _close(mut self):
        self._pool.close()

    def __deinit__(deinit self):
        """Release native decompression resources when the reader is dropped."""
        self._close()

    def _advance(mut self) raises -> Bool:
        if (
            self._workers == 1
            or not self._prefetch
            or self._next_block < self._serial_until
        ):
            return self._serial()
        if not self._pool.active():
            self._start()
        while True:
            if not self._frame_index:
                _wait(self._pool._ptr(), self._group, input=True)
            ref group = self._stream[].groups[self._group]
            var j = self._frame_index
            if j < group.valid:
                var size, n = group.frames[j]
                swap(self._out, group.blocks[j])
                self._frame_index += 1
                self._publish(size, n)
                return True
            if group.error:
                raise Error(group.error)
            if group.terminal:
                return False
            _retire_input(self._pool._ptr(), _group_count(self._workers))
            self._group = (self._group + 1) % _group_count(self._workers)
            self._frame_index = 0

    def _batch_member(mut self, mut data: List[Byte]) raises -> Bool:
        if not self._available():
            return False
        if self._pos:
            data.clear()
            data.extend(Span(self._out)[self._pos : self._end])
        else:
            # Hand the previous window's storage back to the inflater.
            # A header or partial window can have a different capacity.
            if data.capacity() != _LIMIT + 1:
                data = List[Byte]()
            swap(data, self._out)
            data.resize(self._end, 0)
        self._pos = self._end
        return True

    def _prepare_chunk(mut self, end: UInt64) raises:
        # Skip empty members without consuming data or reading past the chunk.
        _ = self._available(end)

    def _available(mut self, end: UInt64 = ~UInt64(0)) raises -> Bool:
        if self._failed:
            raise Error("BGZF reader stopped after an earlier failure")
        if self._finished:
            return False
        self._failed = True
        while self._pos == self._end:
            var offset = self._next_block
            if (UInt64(offset) << 16) >= end:
                self._failed = False
                return False
            try:
                if not self._advance():
                    if self._expect_member:
                        raise Error("Empty BGZF input")
                    self._finished = True
                    self._failed = False
                    return False
            except e:
                raise Error(t"BGZF at compressed byte {offset}: {e}")
        self._failed = False
        return True

    def read_into(mut self, mut dst: Some[ByteSink]) raises:
        """Read from at most one nonempty, verified BGZF member."""
        if not dst.remaining() or not self._available():
            return
        var n = min(dst.remaining(), self._end - self._pos)
        dst.extend(self._out[self._pos : self._pos + n])
        self._pos += n
