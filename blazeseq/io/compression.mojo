"""Detect gzip by content, including nonseekable sources."""

from blazeseq.io.inflate import Engine
from blazeseq.io.readers import Readable, ByteSink, _FileReader
from blazeseq.io.parallel import Parallel, open_parallel, seekable, budget
from blazeseq.io.buffered import BufferedReader


struct GzipDecoder[R: Readable = _FileReader](Readable):
    """Detect gzip by its leading bytes and stream plain input unchanged.

    Use `enable()` on eligible file input to request parallel gzip decoding. If
    the optional backend is absent, decoding continues serially. Use BgzfDecoder
    for BGZF virtual offsets and seeking.
    """

    comptime requires_init = Self.R.requires_init
    """Whether the destination must contain initialized bytes before a read."""
    var input: BufferedReader[Self.R]
    """Buffered input used to detect and decode gzip data."""
    var engine: Optional[Engine]
    """Serial inflater when reading gzip input."""
    var multi: Optional[Parallel]
    """Optional parallel decoder for eligible files."""
    var finished: Bool
    """Whether input processing has completed."""
    var failed: Bool
    """Whether an error has stopped further reading."""
    var boundary: Bool
    """Whether decoding is between gzip members."""

    def __init__(out self, var source: Self.R, chunk: Int = 65536) raises:
        """Take the source and buffer its prefix for gzip detection. The chunk
        size counts input bytes, not decompressed output bytes.
        """
        if chunk < 2:
            raise Error("Compressed buffer requires two bytes")
        self.input = BufferedReader(source^, 2)
        self.engine = None
        self.multi = None
        self.finished = False
        self.failed = False
        self.boundary = False
        self._fill(2)
        if self.compressed():
            self.input.resize_buffer(chunk - 2, chunk)
            self.engine = Engine()

    def __init__(
        out self: GzipDecoder[_FileReader], path: String, *, threads: Int = 1
    ) raises:
        """Open a path with transparent gzip detection. One thread selects
        serial decoding and zero requests automatic sizing.
        """
        self = type_of(self)(open(path, "r"), threads=threads)

    def __init__(
        out self: GzipDecoder[_FileReader],
        var file: FileHandle,
        *,
        threads: Int = 1,
        chunk: Int = 65536,
    ) raises:
        """Take ownership and detect gzip at the current position.

        Parallel decoding requires a seekable file starting at offset zero.
        """
        self = type_of(self)(_FileReader(file^), chunk=chunk)
        if threads < 0 or threads > 4294967295:
            raise Error("Invalid thread count")
        if threads != 1:
            self.enable(budget(threads))

    def eligible(self) raises -> Bool where Self.R == _FileReader:
        """Test whether compressed file input supports parallel
        decompression.
        """
        # The parallel backend starts at byte zero. Detection consumed two
        # bytes, so a later position means the caller supplied a substream.
        ref source = rebind[_FileReader](self.input.source)
        return (
            Bool(self.engine) and seekable(source.handle) and source.tell() == 2
        )

    def enable(mut self, workers: Int) raises where Self.R == _FileReader:
        """Request parallel decoding for a file with more than one worker. A
        missing parallel backend leaves serial decoding active.
        """
        if workers > 1 and self.eligible():
            self.multi = open_parallel(
                rebind[_FileReader](self.input.source).handle, workers
            )
            if self.multi:
                self.engine = None

    def compressed(self) -> Bool:
        """Test the buffered prefix for the gzip magic bytes."""
        return (
            len(self.input) >= 2
            and self.input[0] == 31
            and self.input[1] == 139
        )

    def _fill(mut self, n: Int) raises:
        while len(self.input) < n and not self.input.is_eof():
            _ = self.input.compact_and_fill()

    def read_into(mut self, mut dst: Some[ByteSink]) raises:
        """Append available input to the destination. At EOF no bytes are
        added.
        """
        if self.failed:
            raise Error("Input previously failed")
        if self.finished or not dst.remaining():
            return
        self.failed = True
        self._pump(dst)
        self.failed = False

    def _pump(mut self, mut dst: Some[ByteSink]) raises:
        if self.multi:
            dst.parallel(self.multi.value())
            return
        if not self.engine:
            if len(self.input):
                var n = min(len(self.input), dst.remaining())
                dst.extend(self.input.take(n))
            if dst.remaining() and not self.input.is_eof():
                self.input.source.read_into(dst)
            return
        var initial = dst.remaining()
        while dst.remaining() == initial:
            if self.boundary:
                self._fill(2)
                if not len(self.input):
                    self.finished = True
                    return
                if not self.compressed():
                    raise Error("Invalid gzip trailer")
                self.engine.value().reset()
                self.boundary = False
            self._fill(1)
            var (used, ended) = dst.inflate(
                self.engine.value(), self.input.view()
            )
            _ = self.input.consume(used)
            if ended:
                self.boundary = True
            elif not used and dst.remaining() == initial:
                raise Error("Truncated gzip stream")
