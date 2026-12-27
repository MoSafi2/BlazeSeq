"""Destination adapters for open_writer."""

from blazeseq.alignment.writer import AlignmentWriter
from blazeseq.alignment.header import AlignmentHeader
from blazeseq.alignment.index import IndexFormat
from std.pathlib import Path
from std.utils import Variant
from blazeseq.CONSTS import DEFAULT_CAPACITY
from blazeseq.io.writers import (
    WriterBackend,
    BufferedWriter,
    FileWriter,
    _BorrowedFile,
    _Memory,
)
from blazeseq.io.encode import GzipEncoder, _validate_level


struct Compression(TrivialRegisterPassable):
    """Select output compression independently of the record format."""

    var _code: Int
    comptime auto = Self(0)
    comptime plain = Self(1)
    comptime gzip = Self(2)

    def __init__(out self, code: Int):
        self._code = code

    def _select(
        self, suffix: Bool, level: Optional[Int], capacity: Int
    ) raises -> Bool:
        if capacity <= 0:
            raise Error("Writer capacity must be positive")
        if self._code < 0 or self._code > 2:
            raise Error("Invalid output compression")
        var gzip = self._code == 2 or (self._code == 0 and suffix)
        if gzip:
            _validate_level(level)
        return gzip


struct _Output[S: WriterBackend](WriterBackend):
    comptime _Choice = Variant[Self.S, GzipEncoder[Self.S]]
    var _inner: Self._Choice

    def __init__(
        out self, var dst: Self.S, gzip: Bool, level: Optional[Int]
    ) raises:
        if gzip:
            self._inner = Self._Choice(GzipEncoder(dst^, level=level))
        else:
            self._inner = Self._Choice(dst^)

    def write_once(mut self, data: Span[Byte, _]) raises -> Int:
        if self._inner.isa[Self.S]():
            return self._inner[Self.S].write_once(data)
        return self._inner[GzipEncoder[Self.S]].write_once(data)

    def flush(mut self) raises:
        if self._inner.isa[Self.S]():
            self._inner[Self.S].flush()
        else:
            self._inner[GzipEncoder[Self.S]].flush()

    def close(mut self) raises:
        if self._inner.isa[Self.S]():
            self._inner[Self.S].close()
        else:
            self._inner[GzipEncoder[Self.S]].close()


def open_writer(
    path: String,
    *,
    compression: Compression = .auto,
    level: Optional[Int] = None,
    capacity: Int = DEFAULT_CAPACITY,
) raises -> BufferedWriter[_Output[FileWriter]]:
    """Open a single-use output scope that owns the file.

    Args:
        path: File to create or truncate.
        compression: Use `.auto` for gzip on `.gz` paths, or force `.plain` or `.gzip`.
        level: Gzip level from 0 to 9. Defaults to zlib's setting. Ignored for plain output.
        capacity: Positive buffer size in uncompressed bytes.

    Returns:
        A scope for `with open_writer(path) as writer`.

    Raises:
        Error: Invalid settings, file open failure or encoder initialization failure.
    """
    var gzip = compression._select(path.endswith(".gz"), level, capacity)
    return BufferedWriter(
        _Output(FileWriter(path), gzip, level), capacity=capacity
    )


def open_writer(
    path: Path,
    *,
    compression: Compression = .auto,
    level: Optional[Int] = None,
    capacity: Int = DEFAULT_CAPACITY,
) raises -> BufferedWriter[_Output[FileWriter]]:
    """Accept a Path with the same truncation and suffix rules as a String."""
    return open_writer(
        String(path), compression=compression, level=level, capacity=capacity
    )


def open_writer(
    mut file: FileHandle,
    *,
    compression: Compression = .auto,
    level: Optional[Int] = None,
    capacity: Int = DEFAULT_CAPACITY,
) raises -> BufferedWriter[_Output[_BorrowedFile[origin_of(file)]]]:
    """Borrow a file without closing it. Defaults to plain bytes."""
    var gzip = compression._select(False, level, capacity)
    return BufferedWriter(
        _Output(_BorrowedFile(Pointer(to=file)), gzip, level), capacity=capacity
    )


def open_writer(
    mut output: List[Byte],
    *,
    compression: Compression = .auto,
    level: Optional[Int] = None,
    capacity: Int = DEFAULT_CAPACITY,
) raises -> BufferedWriter[_Output[_Memory[origin_of(output)]]]:
    """Append to a borrowed list. Leave the list untouched until exit."""
    var gzip = compression._select(False, level, capacity)
    return BufferedWriter(
        _Output(_Memory(Pointer(to=output)), gzip, level), capacity=capacity
    )


def open_writer(
    path: String,
    header: AlignmentHeader,
    *,
    workers: Int = 1,
    level: Int = 6,
    index: Bool = False,
    index_format: IndexFormat = .auto,
) raises -> AlignmentWriter[FileWriter]:
    """Select an alignment encoder from a recognized suffix before opening."""
    from blazeseq.alignment.writer import _path

    var bam = path.endswith(".bam")
    var bgzf = path.endswith(".sam.gz") or path.endswith(".sam.bgz")
    if not (bam or bgzf or path.endswith(".sam")):
        raise Error("Expected .sam, .sam.gz, .sam.bgz or .bam")
    return _path(
        path, header, bam, bam or bgzf, workers, level, index, index_format
    )


def open_writer(
    path: Path,
    header: AlignmentHeader,
    *,
    workers: Int = 1,
    level: Int = 6,
    index: Bool = False,
    index_format: IndexFormat = .auto,
) raises -> AlignmentWriter[FileWriter]:
    return open_writer(
        String(path),
        header,
        workers=workers,
        level=level,
        index=index,
        index_format=index_format,
    )
