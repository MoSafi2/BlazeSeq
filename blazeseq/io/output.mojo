"""Destination adapters for open_writer."""

from blazeseq.alignment.writer import AlignmentWriter
from blazeseq.alignment.header import AlignmentHeader
from blazeseq.alignment.index import IndexFormat
from std.pathlib import Path
from std.utils import Variant
from blazeseq.CONSTS import DEFAULT_CAPACITY
from blazeseq.io.readers import BytesIO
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
    """Choose gzip for paths ending in .gz and plain bytes otherwise."""
    comptime plain = Self(1)
    """Write uncompressed bytes regardless of the path suffix."""
    comptime gzip = Self(2)
    """Compress the stream even if the destination has no .gz suffix."""

    def __init__(out self, code: Int):
        """Wrap a compression code. Prefer the auto, plain and gzip
        constants.
        """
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
    """Create or truncate a file and buffer output until flush or scope exit.

    Use `with` so errors from the final flush or close reach the caller.
    Choose a different destination from the input. Supply an alignment
    header to select the SAM or BAM overload.

    Args:
        path: File to create or truncate.
        compression: Automatic gzip for .gz paths, or force plain or gzip.
        level: Gzip level from 0 to 9. Ignored for plain bytes.
        capacity: Positive buffer size in uncompressed bytes.

    Returns:
        A single-use output scope that owns the file.

    Raises:
        Error: Invalid settings, open failure or encoder initialization failure.

    ```mojo
    from blazeseq import FastqReader, open_writer

    var reader = FastqReader("input.fastq")
    with open_writer("output.fastq.gz") as writer:
        while case .some(row) = reader.next_view():
            writer.write(row)
    ```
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
    """Borrow an open file and leave it open when the writer finishes.

    Automatic selection writes plain bytes for a file handle. Pass
    `compression=Compression.gzip` explicitly for gzip. Exit the scope before
    using the file again so the compressor can finish.
    """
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
    """Append serialized bytes to a list and return control on scope exit.

    The writer borrows the list exclusively. Read the result after the
    `with` block finishes, when buffered bytes and any gzip trailer have
    been written. Earlier list contents are preserved.

    Args:
        output: Destination byte list.
        compression: Automatic mode uses plain bytes for a list.
        level: Optional gzip level from 0 to 9.
        capacity: Positive buffer size in bytes.

    Returns:
        A buffered writer for use in a `with` block.

    Raises:
        Error: Invalid settings or encoder initialization failure.
            Output failures can also surface on scope exit.

    ```mojo
    from blazeseq import open_writer

    var output = List[UInt8]()
    with open_writer(output) as writer:
        writer.write("AC", "GT")
    print(len(output))  # 4
    ```
    """
    var gzip = compression._select(False, level, capacity)
    return BufferedWriter(
        _Output(_Memory(Pointer(to=output)), gzip, level), capacity=capacity
    )


@fieldwise_init
struct _BorrowedBytes[o: MutOrigin](WriterBackend):
    var stream: Pointer[BytesIO, Self.o]

    def write_once(mut self, data: Span[Byte, _]) raises -> Int:
        self.stream[].write_bytes(data)
        return len(data)


def open_writer(
    mut output: BytesIO,
    *,
    compression: Compression = .auto,
    level: Optional[Int] = None,
    capacity: Int = DEFAULT_CAPACITY,
) raises -> BufferedWriter[_Output[_BorrowedBytes[origin_of(output)]]]:
    """Borrow a stream and write from its current position.

    Exit the scope to finish any gzip member. Call output.reset() before
    reading the result from the beginning.
    """
    var gzip = compression._select(False, level, capacity)
    return BufferedWriter(
        _Output(_BorrowedBytes(Pointer(to=output)), gzip, level),
        capacity=capacity,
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
    """Write alignments using the header’s reference dictionary.

    The suffix selects plain SAM (.sam), BGZF SAM (.sam.gz or .sam.bgz)
    or BAM (.bam). Use a new output path and check for errors on exit.

    Args:
        path: File to create or truncate.
        header: Source header with the reference IDs used by the rows.
        workers: Worker budget for BGZF output.
        level: Compression level for BGZF blocks.
        index: Build an index while writing coordinate-sorted input.
        index_format: Select BAI, CSI or automatic format selection.

    Raises:
        Error: The suffix, settings or destination cannot be used.

    ```mojo
    from blazeseq import BamReader, open_writer

    var reader = BamReader("input.bam")
    with open_writer("output.bam", reader.header()) as writer:
        while case .some(row) = reader.next_view():
            writer.write(row)
    ```
    """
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
    """Open a SAM or BAM destination from a Path and a reference header. The
    string overload describes suffixes, compression and indexing. Exit the
    scope to finish the file and surface delayed errors.
    """
    return open_writer(
        String(path),
        header,
        workers=workers,
        level=level,
        index=index,
        index_format=index_format,
    )
