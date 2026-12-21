"""Sequential BGZF decompression with independent, verified gzip members."""

from blazeseq.io.buffered import BufferedReader
from .bgzf_backend import BgzfBackend, _Decoder
from blazeseq.io.readers import ByteSink, Reader

comptime _LIMIT = 65536


def _u16(data: Span[Byte, _], i: Int) -> Int:
    return Int(data[i]) | (Int(data[i + 1]) << 8)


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


struct BgzfReader[R: Reader](Reader):
    """Feed a byte reader containing BGZF members. A short read is not EOF.

    Returns bytes from at most one nonempty member per call. This ensures a
    corrupt later block cannot mask valid bytes from a preceding block.
    """

    comptime requires_init = False
    """BGZF fills uninitialized destinations."""
    var _input: BufferedReader[Self.R]
    var _decoder: _Decoder
    var _out: List[Byte]
    var _pos: Int
    var _end: Int
    var _finished: Bool
    var _failed: Bool
    var _last_empty: Bool

    def __init__(
        out self, var source: Self.R, *, backend: BgzfBackend = .auto
    ) raises:
        """Wrap a source of compressed BGZF members.

        Args:
            source: Byte reader containing complete BGZF members.
            backend: Decoder choice. Automatic selection prefers libdeflate.

        Raises:
            If the requested decoder cannot be initialized.
        """
        self._input = BufferedReader(source^, _LIMIT * 2)
        self._decoder = _Decoder(backend)
        # One spare byte lets zlib finish the trailer even at maximum ISIZE.
        self._out = List[Byte](length=_LIMIT + 1, fill=0)
        self._pos = 0
        self._end = 0
        self._finished = False
        self._failed = False
        self._last_empty = False

    def backend(self) -> BgzfBackend:
        """Report the resolved BGZF decoder.

        Returns:
            The active libdeflate or zlib backend.
        """
        return self._decoder.backend()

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

    def _decode(mut self) raises:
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
        var block = self._input.take(size)
        var n = _u16(block, size - 4) + (_u16(block, size - 2) << 16)
        if n > _LIMIT:
            raise Error("Oversized BGZF ISIZE")
        self._decoder.decode(block, Span(self._out), n)
        self._pos = 0
        self._end = n
        self._last_empty = n == 0

    def read_into(mut self, mut dst: Some[ByteSink]) raises:
        """Read from at most one nonempty, verified BGZF member."""
        if self._failed:
            raise Error("BGZF reader stopped after an earlier failure")
        if self._finished or not dst.remaining():
            return
        self._failed = True
        while self._pos == self._end:
            var offset = self._input.stream_position()
            try:
                if not len(self._input) and not self._input.is_eof():
                    _ = self._input.compact_and_fill()
                if not len(self._input):
                    if offset == 0:
                        raise Error("Empty BGZF input")
                    self._finished = True
                    self._failed = False
                    return
                self._decode()
            except e:
                raise Error("BGZF at compressed byte ", offset, ": ", e)
        var n = min(dst.remaining(), self._end - self._pos)
        dst.extend(self._out[self._pos : self._pos + n])
        self._pos += n
        self._failed = False
