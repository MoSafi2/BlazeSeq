"""Scoped SAM and BAM output with optional coordinate indexing."""

from std.pathlib import Path
from blazeseq.io.bgzf import VirtualOffset
from blazeseq.io.bgzf_writer import BgzfEncoder, BLOCK
from blazeseq.io.writers import (
    WriterBackend,
    BufferedWriter,
    WriterHandle,
    FileWriter,
    _Memory,
    _BorrowedFile,
)
from blazeseq.sam.record import SamView, SamRecord
from blazeseq.bam.record import BamView, BamRecord
from .record import Alignment
from .header import AlignmentHeader
from .index import IndexBuilder, IndexFormat
from .binary import size32
from .encode import check, sam, bam, bam_header, _Text


@fieldwise_init
struct _Mark(ImplicitlyCopyable):
    var limit: Int
    var id: Int
    var start: Int
    var end: Int
    var unmapped: Bool


struct _Sidecar(Movable):
    var builder: IndexBuilder
    var path: String
    var marks: List[_Mark]
    var offset: Int
    var resolved: Int
    var previous: VirtualOffset
    var last_id: Int
    var last_pos: Int
    var tail: Bool

    def __init__(
        out self, h: AlignmentHeader, path: String, fmt: IndexFormat
    ) raises:
        self.builder = IndexBuilder(h, format=fmt)
        self.path = path + (".csi" if self.builder._index.is_csi() else ".bai")
        self.marks = List[_Mark]()
        self.offset = 0
        self.resolved = 0
        self.previous = VirtualOffset(0)
        self.last_id = -1
        self.last_pos = -1
        self.tail = False

    def record[A: Alignment](mut self, row: A, id: Int, size: Int) raises:
        # Validate before submitting bytes. IndexBuilder normally sees the row
        # only after compression, too late to recover from an ordering error.
        var start = row.start().or_else(-1)
        var end = row.overlap_end().or_else(-1)
        var unmapped = row.flags().is_unmapped()
        if id < 0 and start < 0 and unmapped:
            self.tail = True
        else:
            if id < 0 or start < 0:
                raise Error("Incomplete alignment coordinates")
            if (
                self.tail
                or id < self.last_id
                or (id == self.last_id and start < self.last_pos)
            ):
                raise Error("Alignment records out of coordinate order")
            if end > 1 << (14 + 3 * self.builder._index._depth):
                raise Error("Alignment outside index coordinate range")
            self.last_id = id
            self.last_pos = start
        self.offset += size
        self.marks.append(_Mark(self.offset, id, start, end, unmapped))

    def resolve(mut self, starts: List[Int], size: Int) raises:
        # Only scalar metadata survives a write. No reader spans cross calls.
        var count = 0
        for mark in self.marks:
            var delta = mark.limit - self.resolved
            if delta > size:
                break
            var limit = VirtualOffset(
                starts[len(starts) - 1], 0
            ) if delta == size else VirtualOffset(
                starts[delta // BLOCK], delta % BLOCK
            )
            if mark.id != -2:
                self.builder._add_interval(
                    mark.id,
                    mark.start,
                    mark.end,
                    mark.unmapped,
                    self.previous,
                    limit,
                )
            self.previous = limit
            count += 1
        self.resolved += size
        if count:
            for i in range(count, len(self.marks)):
                self.marks[i - count] = self.marks[i]
            self.marks.resize(len(self.marks) - count, _Mark(0, 0, 0, 0, False))

    def finish(deinit self) raises:
        if len(self.marks):
            raise Error("Unresolved BAM index offsets")
        var index = self.builder^.finish()
        index.write(self.path)


struct _Stream[S: WriterBackend](WriterBackend):
    var plain: Optional[Self.S]
    var compressed: Optional[BgzfEncoder[Self.S]]
    var index: Optional[_Sidecar]

    def __init__(
        out self,
        var sink: Self.S,
        bgzf: Bool,
        workers: Int,
        level: Int,
        var sidecar: Optional[_Sidecar],
    ) raises:
        self.index = sidecar^
        if bgzf:
            self.plain = None
            self.compressed = BgzfEncoder(sink^, workers=workers, level=level)
        else:
            self.plain = sink^
            self.compressed = None

    def write_once(mut self, data: Span[Byte, _]) raises -> Int:
        if self.plain:
            return self.plain.value().write_once(data)
        ref encoder = self.compressed.value()
        var before = encoder.used
        var n = encoder.write_once(data)
        var emitted = before + n - encoder.used
        if self.index and emitted:
            self.index.value().resolve(encoder.starts, emitted)
        return n

    def flush(mut self) raises:
        if self.plain:
            self.plain.value().flush()
        else:
            ref encoder = self.compressed.value()
            var size = encoder.used
            encoder.flush()
            if self.index and size:
                self.index.value().resolve(encoder.starts, size)

    def close(mut self) raises:
        if self.plain:
            self.plain.value().close()
        else:
            self.flush()
            self.compressed.value().close()
            if self.index:
                var sidecar = self.index.take()
                sidecar^.finish()


struct AlignmentWriter[S: WriterBackend](Movable):
    """Single-use scope. The header snapshot never borrows the input reader."""

    var _scope: BufferedWriter[_Stream[Self.S]]
    var _header: Optional[AlignmentHeader]
    var _bam: Bool

    def __init__(
        out self,
        var sink: Self.S,
        h: AlignmentHeader,
        binary: Bool,
        bgzf: Bool,
        workers: Int,
        level: Int,
        var sidecar: Optional[_Sidecar],
    ) raises:
        self._scope = BufferedWriter(
            _Stream(sink^, bgzf, workers, level, sidecar^)
        )
        self._header = h.copy()
        self._bam = binary

    def __enter__(mut self) raises -> AlignmentWriterHandle[Self.S]:
        var out_stream = self._scope.__enter__()
        var h = self._header.take()
        var data = List[Byte]()
        if self._bam:
            bam_header(data, h)
        else:
            data = h.sam_bytes()
        ref index = out_stream._state[].backend.value().index
        if index:
            index.value().offset = len(data)
            index.value().marks.append(_Mark(len(data), -2, 0, 0, False))
        out_stream.write_bytes(data)
        return AlignmentWriterHandle(
            out_stream^, h^, self._bam, List[Byte](), _Text()
        )

    def __exit__(mut self) raises:
        self._scope.__exit__()

    def __exit__[E: Movable](mut self, err: E) -> Bool:
        return self._scope.__exit__(err)


@fieldwise_init
struct AlignmentWriterHandle[S: WriterBackend](Movable):
    """Write checked records within the lifetime of an alignment output scope.
    """

    var _out: WriterHandle[_Stream[Self.S]]
    var _header: AlignmentHeader
    var _bam: Bool
    var _data: List[Byte]
    var _text: _Text

    def flush(mut self) raises:
        self._out.flush()

    def write[A: Alignment](mut self, row: A) raises:
        """Serialize a logical alignment. Record errors leave output usable."""
        self._out._state[].check()
        var id, mate = check(row, self._header)
        if self._bam:
            self._data.clear()
            bam(self._data, row, id, mate)
            ref index = self._out._state[].backend.value().index
            if index:
                index.value().record(row, id, len(self._data))
            self._out.write_bytes(self._data)
        else:
            self._text.data.clear()
            sam(self._text, row, self._header, id, mate)
            self._out.write_bytes(self._text.data)

    def write_raw(mut self, row: SamRecord) raises:
        self.write_raw(row.view())

    def write_raw(mut self, row: BamRecord) raises:
        self.write_raw(row.view())

    def write_raw[o: ImmOrigin](mut self, row: SamView[o]) raises:
        """Validate and retain the original SAM fields, with a single LF."""
        self._out._state[].check()
        if self._bam or not len(row._data):
            raise Error("Expected an encoded SAM row for SAM output")
        _ = check(row, self._header)
        self._out.write_bytes(row._data)
        self._out.write_bytes(StringSpan("\n").as_bytes())

    def write_raw[
        o: ImmOrigin, h: ImmOrigin
    ](mut self, row: BamView[o, h]) raises:
        """Validate and retain the BAM payload, recomputing its length prefix.
        """
        self._out._state[].check()
        if not self._bam:
            raise Error("Cannot write raw BAM to SAM")
        var id, _ = check(row, self._header)
        self._data.clear()
        size32(self._data, len(row._data))
        ref index = self._out._state[].backend.value().index
        if index:
            index.value().record(row, id, len(row._data) + 4)
        self._out.write_bytes(self._data)
        self._out.write_bytes(row._data)


def _path(
    path: String,
    header: AlignmentHeader,
    binary: Bool,
    bgzf: Bool,
    workers: Int,
    level: Int,
    index: Bool,
    fmt: IndexFormat,
) raises -> AlignmentWriter[FileWriter]:
    if workers < 1 or workers > 64 or level < 0 or level > 12:
        raise Error("Invalid alignment compression options")
    var sidecar = Optional[_Sidecar](None)
    if index:
        if not binary:
            raise Error("Integrated indexing requires BAM output")
        sidecar = _Sidecar(header, path, fmt)
    return AlignmentWriter(
        FileWriter(path), header, binary, bgzf, workers, level, sidecar^
    )


def BamWriter(
    path: String,
    header: AlignmentHeader,
    *,
    workers: Int = 1,
    level: Int = 6,
    index: Bool = False,
    index_format: IndexFormat = .auto,
) raises -> AlignmentWriter[FileWriter]:
    """Open BGZF BAM with optional coordinate-sorted BAI or CSI output."""
    return _path(path, header, True, True, workers, level, index, index_format)


def SamWriter(
    path: String, header: AlignmentHeader, *, workers: Int = 1, level: Int = 6
) raises -> AlignmentWriter[FileWriter]:
    """Open SAM with BGZF compression for .gz and .bgz filenames."""
    return _path(
        path,
        header,
        False,
        path.endswith(".gz") or path.endswith(".bgz"),
        workers,
        level,
        False,
        .auto,
    )


def BamWriter(
    path: Path,
    header: AlignmentHeader,
    *,
    workers: Int = 1,
    level: Int = 6,
    index: Bool = False,
    index_format: IndexFormat = .auto,
) raises -> AlignmentWriter[FileWriter]:
    return BamWriter(
        String(path),
        header,
        workers=workers,
        level=level,
        index=index,
        index_format=index_format,
    )


def BamWriter(
    mut dst: FileHandle,
    header: AlignmentHeader,
    *,
    workers: Int = 1,
    level: Int = 6,
) raises -> AlignmentWriter[_BorrowedFile[origin_of(dst)]]:
    return AlignmentWriter(
        _BorrowedFile(Pointer(to=dst)), header, True, True, workers, level, None
    )


def BamWriter(
    mut dst: List[Byte],
    header: AlignmentHeader,
    *,
    workers: Int = 1,
    level: Int = 6,
) raises -> AlignmentWriter[_Memory[origin_of(dst)]]:
    return AlignmentWriter(
        _Memory(Pointer(to=dst)), header, True, True, workers, level, None
    )


def SamWriter(
    path: Path, header: AlignmentHeader, *, workers: Int = 1, level: Int = 6
) raises -> AlignmentWriter[FileWriter]:
    return SamWriter(String(path), header, workers=workers, level=level)


def SamWriter(
    mut dst: FileHandle,
    header: AlignmentHeader,
    *,
    workers: Int = 1,
    level: Int = 6,
    bgzf: Bool = False,
) raises -> AlignmentWriter[_BorrowedFile[origin_of(dst)]]:
    return AlignmentWriter(
        _BorrowedFile(Pointer(to=dst)),
        header,
        False,
        bgzf,
        workers,
        level,
        None,
    )


def SamWriter(
    mut dst: List[Byte],
    header: AlignmentHeader,
    *,
    workers: Int = 1,
    level: Int = 6,
    bgzf: Bool = False,
) raises -> AlignmentWriter[_Memory[origin_of(dst)]]:
    return AlignmentWriter(
        _Memory(Pointer(to=dst)), header, False, bgzf, workers, level, None
    )
