"""Sequential BGZF decompression with independent, verified gzip members."""

from ._pool import _Pool, _Ring, _Task
from blazeseq.io.buffered import BufferedReader
from .bgzf_backend import BgzfBackend, _Decoder
from blazeseq.io.readers import (
    ByteSink,
    Reader,
    Tellable,
    Seekable,
    _can_seek,
    _can_tell,
)

comptime _LIMIT = 65536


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
    """BGZF position with a 48-bit compressed address and 16-bit byte offset."""

    var packed: UInt64
    """Raw BAI/CSI representation."""

    def __init__(out self, packed: UInt64):
        """Wrap a packed index offset."""
        self.packed = packed

    def __init__(out self, compressed: Int, within: Int) raises:
        """Combine a member address and an offset within its output."""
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


struct _Slot(_Task):
    # One worker owns the slot until it publishes completion.
    var decoder: _Decoder
    var data: List[Byte]
    var output: List[Byte]
    var size: Int
    var error: String

    def __init__(out self, backend: BgzfBackend) raises:
        self.decoder = _Decoder(backend)
        self.data = List[Byte](capacity=_LIMIT)
        self.output = List[Byte](length=_LIMIT + 1, fill=0)
        self.size = 0
        self.error = String()

    def load(mut self, data: Span[Byte, _], n: Int):
        self.data.clear()
        self.data.extend(data)
        self.size = n
        self.output.resize(_LIMIT + 1, 0)
        self.error = String()

    def run(mut self):
        if self.error:
            return
        try:
            self.decoder.decode(Span(self.data), Span(self.output), self.size)
        except e:
            self.error = String(e)


trait _BgzfSource(Reader, Tellable):
    """A refill publishes bytes from one member, allowing read-ahead correction.
    """

    def _batch_member(mut self, mut slot: _Slot) raises -> Tuple[Int, Int]:
        ...

    def _batch_prefetch(self) -> Bool:
        ...

    def _tell(self, unread: Int) -> VirtualOffset:
        ...

    def backend(self) -> BgzfBackend:
        ...

    def workers(self) -> Int:
        ...

    def missing_eof_marker(self) -> Bool:
        ...


comptime _positioned[R: Reader] = conforms_to(R, _BgzfSource) and _can_tell[
    R, VirtualOffset
]
comptime _indexed[R: Reader] = _positioned[R] and _can_seek[R, VirtualOffset]


struct BgzfReader[R: Reader](Seekable where _can_seek[R, Int], _BgzfSource):
    """Feed a byte reader containing BGZF members. A short read is not EOF.

    Returns bytes from at most one nonempty member per call. This ensures a
    corrupt later block cannot mask valid bytes from a preceding block.
    With multiple workers, file and memory sources keep at most twice the
    worker count in flight. One caller admits members and retires them in
    order while background workers inflate independently.
    """

    comptime Position = VirtualOffset
    comptime requires_init = False
    """BGZF fills uninitialized destinations."""
    var _input: BufferedReader[Self.R]
    var _decoder: _Decoder
    var _out: List[Byte]
    var _workers: Int
    var _pool: Optional[_Pool[_Slot]]
    var _members: _Ring
    var _input_done: Bool
    var _next_block: Int
    var _block: Int
    var _pos: Int
    var _end: Int
    var _finished: Bool
    var _failed: Bool
    var _last_empty: Bool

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
            workers: Maximum parallel decoder tasks, from 1 to 64.

        Raises:
            If the requested decoder cannot be initialized.
        """
        if workers < 1 or workers > 64:
            raise Error("Expected 1 to 64 BGZF workers")
        self._workers = workers
        self._next_block = 0
        self._members = _Ring(0, workers * 2, 0, 0)
        self._input_done = False
        self._pool = None
        self._input = BufferedReader(source^, _LIMIT * 2)
        self._decoder = _Decoder(backend)
        if workers > 1:
            var jobs = List[_Slot](capacity=self._members.width)
            for _ in range(self._members.width):
                jobs.append(_Slot(self._decoder.backend()))
            self._pool = _Pool(jobs^, workers)
        # One spare byte lets zlib finish the trailer even at maximum ISIZE.
        self._out = List[Byte](length=_LIMIT + 1, fill=0)
        self._block = 0
        self._pos = 0
        self._end = 0
        self._finished = False
        self._failed = False
        self._last_empty = False

    def workers(self) -> Int:
        """Return the configured limit on simultaneous decoder tasks."""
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
        """Seek a file or memory source, discarding read-ahead and prior EOF."""
        var addr = position.compressed()
        self._failed = True
        self._input.source.seek(rebind[Self.R.Position](addr))
        self._input._after_seek(addr)
        self._next_block = addr
        # No worker touches the source. Retire old slots before reuse.
        while self._members.count:
            _ = self._retire()
        self._input_done = False
        self._finished = False
        self._last_empty = False
        self._pos = 0
        self._end = 0
        if position.within() != 0:
            self._decode()
            if position.within() > self._end:
                raise Error("BGZF offset beyond member")
            self._pos = position.within()
        self._failed = False

    def exhausted(self) -> Bool:
        """Return whether the source has reached clean EOF."""
        return self._finished

    def missing_eof_marker(self) -> Bool:
        """True after clean exhaustion without a terminal empty member."""
        return self._finished and not self._last_empty

    def _ensure(mut self, n: Int) raises:
        while len(self._input) < n and not self._input.is_eof():
            _ = self._input.compact_and_fill()
        if len(self._input) < n:
            raise Error("Truncated BGZF member")

    def _frame(mut self) raises -> Tuple[Int, Int]:
        self._ensure(12)
        var prefix = self._input.peek(12)
        if (
            prefix[0] != 31
            or prefix[1] != 139
            or prefix[2] != 8
            or prefix[3] != 4
        ):
            raise Error("Expected BGZF gzip header with FEXTRA")
        var end = 12 + _u16(prefix, 10)
        if end > _LIMIT - 10:
            raise Error("Oversized BGZF header")
        self._ensure(end)
        var size = _block_size(self._input.peek(end))
        self._ensure(size)
        var block = self._input.peek(size)
        var n = _u16(block, size - 4) + (_u16(block, size - 2) << 16)
        if n > _LIMIT:
            raise Error("Oversized BGZF ISIZE")
        return size, n

    def _decode(mut self) raises:
        self._block = self._next_block
        var (size, n) = self._frame()
        self._decoder.decode(self._input.take(size), Span(self._out), n)
        self._next_block += size
        self._pos = 0
        self._end = n
        self._last_empty = n == 0

    def _batch_prefetch(self) -> Bool:
        from .readers import FileReader, MemoryReader

        return Self.R == FileReader or Self.R == MemoryReader

    def _batch_member(mut self, mut slot: _Slot) raises -> Tuple[Int, Int]:
        """Hand off an ordered member to a consuming traversal.

        Return compressed position and 0 (EOF), 1 (already verified or
        failed during header read-ahead), or 2 (needs inflation).
        """
        slot.error = String()
        if self._failed:
            raise Error("BGZF reader stopped after an earlier failure")
        if self._pos < self._end:
            slot.size = self._end - self._pos
            slot.output.clear()
            slot.output.extend(Span(self._out)[self._pos : self._end])
            self._pos = self._end
            return self._block, 1
        var offset = self._next_block
        if self._members.count:
            # Hand off already submitted work exactly once. The consuming
            # traversal owns subsequent admissions through its own pool.
            var i = self._retire()
            swap(self._pool.value().slot(i), slot)
            self._next_block += len(slot.data)
            if not self._members.count:
                self._pool = None
            return offset, 1
        if self._pool:
            self._pool = None
        if self._input_done:
            return offset, 0
        try:
            var (size, n) = self._next_frame()
            if not size:
                return offset, 0
            slot.load(self._input.take(size), n)
            self._next_block += size
            return offset, 2
        except e:
            raise Error("BGZF at compressed byte ", offset, ": ", e)

    def _next_frame(mut self) raises -> Tuple[Int, Int]:
        if not len(self._input) and not self._input.is_eof():
            _ = self._input.compact_and_fill()
        if not len(self._input):
            return 0, 0
        return self._frame()

    def _admit(mut self):
        # A slot stays charged through completion until the consumer
        # retires it. No speculative reads on a potentially blocking source.
        while (
            not self._input_done and self._members.count < self._members.width
        ):
            if self._members.count and not self._batch_prefetch():
                return
            var i = self._members.next()
            try:
                var (size, n) = self._next_frame()
                if not size:
                    self._input_done = True
                    return
                self._pool.value().slot(i).load(self._input.take(size), n)
            except e:
                # Keep the error behind every earlier member, including
                # earlier decode failures that have yet to finish.
                ref slot = self._pool.value().slot(i)
                slot.data.clear()
                slot.error = String(e)
                if not slot.error:
                    slot.error = "BGZF input failure"
                self._input_done = True
                self._members.count += 1
                return
            self._members.count += 1
            self._pool.value().submit(i, True)

    def _retire(mut self) -> Int:
        var i = self._members.front()
        self._pool.value().wait(i)
        self._members.pop()
        return i

    def _advance(mut self) raises -> Bool:
        if self._workers == 1:
            if not len(self._input) and not self._input.is_eof():
                _ = self._input.compact_and_fill()
            if not len(self._input):
                return False
            self._decode()
            return True
        self._admit()
        if not self._members.count:
            return False
        var i = self._retire()
        ref slot = self._pool.value().slot(i)
        if slot.error:
            raise Error(slot.error)
        self._block = self._next_block
        self._next_block += len(slot.data)
        swap(self._out, slot.output)
        self._pos = 0
        self._end = slot.size
        self._last_empty = self._end == 0
        return True

    def read_into(mut self, mut dst: Some[ByteSink]) raises:
        """Read from at most one nonempty, verified BGZF member."""
        if self._failed:
            raise Error("BGZF reader stopped after an earlier failure")
        if self._finished or not dst.remaining():
            return
        self._failed = True
        while self._pos == self._end:
            var offset = self._next_block
            try:
                if not self._advance():
                    if offset == 0:
                        raise Error("Empty BGZF input")
                    self._finished = True
                    self._failed = False
                    return
            except e:
                raise Error("BGZF at compressed byte ", offset, ": ", e)
        var n = min(dst.remaining(), self._end - self._pos)
        dst.extend(self._out[self._pos : self._pos + n])
        self._pos += n
        self._failed = False
