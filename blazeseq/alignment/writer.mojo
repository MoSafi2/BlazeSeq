"""Scoped SAM and BAM output with optional coordinate indexing."""

from std.pathlib import Path
from std.memory import ArcPointer
from max.gpu.host import DeviceContext, DeviceEvent
from blazeseq.bam.device import DeviceBamBatch, StagedBamBatch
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
from blazeseq.sam.batch import SamBatch
from blazeseq.sam.record import SamView, SamRecord
from blazeseq.bam.record import BamView, BamRecord
from blazeseq.bam.batch import BamBatch
from blazeseq.bam.encoded import BamBatchView
from .decoded import DecodedAlignmentBatch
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


struct _Download(Movable):
    """Retain the source allocations until both active prefixes have arrived."""

    var host: StagedBamBatch
    var done: DeviceEvent
    var source: Optional[DeviceBamBatch]

    def __init__(out self, ctx: DeviceContext, batch: DeviceBamBatch) raises:
        self.host = StagedBamBatch(
            ctx.enqueue_create_host_buffer[.uint8](batch.num_bytes),
            ctx.enqueue_create_host_buffer[.int64](batch.num_records + 1),
        )
        self.done = ctx.create_event()
        self.source = None

    def start(mut self, ctx: DeviceContext, batch: DeviceBamBatch) raises:
        if len(self.host.data) < batch.num_bytes:
            self.host.data = ctx.enqueue_create_host_buffer[.uint8](
                batch.num_bytes
            )
        if len(self.host.offsets) <= batch.num_records:
            self.host.offsets = ctx.enqueue_create_host_buffer[.int64](
                batch.num_records + 1
            )
        var src = DeviceBamBatch(batch.data.copy(), batch.offsets.copy())
        src.num_bytes = batch.num_bytes
        src.num_records = batch.num_records
        batch._enqueue_download(ctx, self.host)
        try:
            ctx.stream().record_event(self.done)
        except err:
            ctx.stream().synchronize()
            raise err^
        self.source = src^

    def __deinit__(deinit self):
        if self.source:
            try:
                self.done.synchronize()
            except:
                pass


struct _Stream[S: WriterBackend](WriterBackend):
    var plain: Optional[Self.S]
    var compressed: Optional[BgzfEncoder[Self.S]]
    var index: Optional[_Sidecar]
    var pending: Optional[_Download]

    def __init__(
        out self,
        var sink: Self.S,
        bgzf: Bool,
        workers: Int,
        level: Int,
        var sidecar: Optional[_Sidecar],
    ) raises:
        self.pending = None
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
    """Open one output scope using a snapshot of the header. Later edits to the
    source header do not change the output dictionary.
    """

    var _scope: BufferedWriter[_Stream[Self.S]]
    var _header: ArcPointer[AlignmentHeader]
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
        """Initialize output with the supplied header, encoding, compression
        settings and optional index. Prefer SamWriter or BamWriter.
        """
        self._scope = BufferedWriter(
            _Stream(sink^, bgzf, workers, level, sidecar^)
        )
        self._header = ArcPointer(h.copy())
        self._bam = binary

    def __enter__(mut self) raises -> AlignmentWriterHandle[Self.S]:
        """Borrow a handle for writing records within this scope."""
        var out_stream = self._scope.__enter__()
        ref h = self._header[]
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
            out_stream^,
            self._header.copy(),
            self._bam,
            List[Byte](),
            _Text(),
            None,
        )

    def __exit__(mut self) raises:
        """Finish pending output when the scope ends and propagate write
        failures.
        """
        var out_stream = WriterHandle(self._scope._state.copy())
        try:
            _ = _drain_download(out_stream, self._header[])
        except err:
            _ = self._scope.__exit__(err)
            raise err^
        self._scope.__exit__()

    def __exit__[E: Movable](mut self, err: E) -> Bool:
        """Attempt to finish pending output while preserving the original
        exception.
        """
        try:
            self.__exit__()
        except:
            pass
        return False


@fieldwise_init
struct AlignmentWriterHandle[S: WriterBackend](Movable):
    """Write checked records within the lifetime of an alignment output scope.

    Use `write()` for logical rows and conversion, or `write_raw()` for
    compatible encoded input. Device downloads can still be pending when a
    call returns. Check scope exit for deferred failures. A rejected logical
    row can be fixed and resubmitted. Stop after an I/O or compression error.

    ```mojo
    from blazeseq import SamReader, BamWriter

    var reader = SamReader("reads.sam")
    with BamWriter("copy.bam", reader.header()) as writer:
        while case .some(row) = reader.next_view():
            writer.write(row)
    ```
    """

    var _out: WriterHandle[_Stream[Self.S]]
    var _header: ArcPointer[AlignmentHeader]
    var _bam: Bool
    var _data: List[Byte]
    var _text: _Text
    var _spare: Optional[_Download]

    def _drain(mut self) raises:
        self._out._state[].check()
        if self._out._state[].backend.value().pending:
            self._spare = _drain_download(self._out, self._header[])

    def flush(mut self) raises:
        """Drain pending output, including deferred work, before continuing. A
        failed flush ends usable output.
        """
        self._drain()
        self._out.flush()

    def write(mut self, batch: SamBatch) raises:
        """Serialize rows in order. Earlier successful writes survive errors."""
        for row in batch:
            self.write(row)

    def write(mut self, batch: BamBatch) raises:
        """Serialize rows in order. Earlier successful writes survive errors."""
        for row in batch:
            self.write(row)

    def write(mut self, batch: DecodedAlignmentBatch) raises:
        """Serialize rows in order. Earlier successful writes survive errors."""
        for row in batch:
            self.write(row)

    def write[A: Alignment](mut self, row: A) raises:
        """Validate and serialize an alignment in the writer’s format. For
        example, pass a SAM row to a BAM writer for conversion. A rejected
        record can be corrected and retried. Stop on output failure.
        """
        self._drain()
        var id, mate = check(row, self._header[])
        if self._bam:
            self._data.clear()
            bam(self._data, row, id, mate)
            ref index = self._out._state[].backend.value().index
            if index:
                index.value().record(row, id, len(self._data))
            self._out.write_bytes(self._data)
        else:
            self._text.data.clear()
            sam(self._text, row, self._header[], id, mate)
            ref index = self._out._state[].backend.value().index
            if index:
                index.value().record(row, id, len(self._text.data))
            self._out.write_bytes(self._text.data)

    def device_batches(
        mut self, ctx: DeviceContext
    ) raises -> _DeviceOutput[Self.S, origin_of(self)]:
        """Write a stream of native device batches to BAM.

        Use this scope to associate a single context with multiple downloads.
        A write can queue a transfer before the previous batch is written.
        The scope drains pending work on exit, so handle errors around the
        entire scope. Use `write()` on host rows for format conversion.

        Args:
            ctx: Context ordering device writes and subsequent downloads.

        Returns:
            A scoped output handle accepting `write_raw(batch)`. Reuse device
            storage on the same stream or flush before unordered reuse.

        Raises:
            Error: Output is SAM or the writer is unusable.

        ```mojo
        from blazeseq import BamReader, BamWriter
        from max.gpu.host import DeviceContext

        with DeviceContext() as ctx:
            var stream = BamReader("input.bam").device_batches(ctx)
            with BamWriter("output.bam", stream.header()) as writer:
                with writer.device_batches(ctx) as sink:
                    while case .some(batch) = stream.next_batch():
                        sink.write_raw(batch)
        ```
        """
        self._out._state[].check()
        if not self._bam:
            raise Error("Cannot write raw BAM to SAM")
        return _DeviceOutput(Pointer(to=self), ctx.copy().into_unknown_target())

    def write_raw(mut self, batch: DeviceBamBatch, ctx: DeviceContext) raises:
        """Queue this download before writing the previous batch.

        Reuse the source on the same stream. Flush before unordered reuse.
        Deferred validation and transfer errors can surface on scope exit.

        Keep the source buffers alive until queued reads complete. Call
        `flush()` to surface pending failures before leaving the scope.
        """
        self._out._state[].check()
        if not self._bam:
            raise Error("Cannot write raw BAM to SAM")
        batch._check_extents()
        var slot = self._spare.take() if self._spare else _Download(ctx, batch)
        try:
            slot.start(ctx, batch)
            self._drain()
        except err:
            self._out._state[].failure = err.copy()
            raise err^
        self._out._state[].backend.value().pending = slot^

    def write_raw(mut self, batch: SamBatch) raises:
        """Check each SAM row and write its original fields with one LF."""
        self._drain()
        if self._bam:
            raise Error("Cannot write raw SAM to BAM")
        for row in batch:
            self.write_raw(row)

    def write_raw(mut self, batch: BamBatch) raises:
        """Write native BAM rows in input order with the usual row checks."""
        for row in batch:
            self.write_raw(row)

    def write_raw[
        d: ImmOrigin, o: ImmOrigin
    ](mut self, batch: BamBatchView[d, o]) raises:
        """Write framed rows in caller order, resolving IDs in this header.

        The caller supplies bytes using the output dictionary. An error on
        a later row does not roll back earlier accepted rows.
        """
        self._drain()
        if not self._bam:
            raise Error("Cannot write raw BAM to SAM")
        _write_framed(self._out, self._header[], batch)

    def write_raw(mut self, row: SamRecord) raises:
        """Validate and write an owned SAM record, preserving its original
        fields with one trailing line feed. Requires SAM output.
        """
        self.write_raw(row.view())

    def write_raw(mut self, row: BamRecord) raises:
        """Validate and write an owned BAM payload with a new length prefix.
        Requires BAM output.
        """
        self.write_raw(row.view())

    def write_raw[o: ImmOrigin](mut self, row: SamView[o]) raises:
        """Validate and retain the original SAM fields, with a single LF."""
        self._drain()
        if self._bam or not len(row._data):
            raise Error("Expected an encoded SAM row for SAM output")
        var id, _ = check(row, self._header[])
        ref index = self._out._state[].backend.value().index
        if index:
            index.value().record(row, id, len(row._data) + 1)
        self._out.write_bytes(row._data)
        self._out.write_bytes(StringSpan("\n").as_bytes())

    def write_raw[
        o: ImmOrigin, h: ImmOrigin
    ](mut self, row: BamView[o, h]) raises:
        """Validate and retain the BAM payload, recomputing its length prefix.
        """
        self._drain()
        if not self._bam:
            raise Error("Cannot write raw BAM to SAM")
        var id, _ = check(row, self._header[])
        self._data.clear()
        size32(self._data, len(row._data))
        ref index = self._out._state[].backend.value().index
        if index:
            index.value().record(row, id, len(row._data) + 4)
        self._out.write_bytes(self._data)
        self._out.write_bytes(row._data)


def _write_framed[
    S: WriterBackend, d: ImmOrigin, o: ImmOrigin
](
    mut dst: WriterHandle[_Stream[S]],
    header: AlignmentHeader,
    batch: BamBatchView[d, o],
) raises:
    for i in range(len(batch)):
        var row = batch.row(i, header)
        var id, _ = check(row, header)
        var encoded = batch.encoded_record(i)
        ref index = dst._state[].backend.value().index
        if index:
            index.value().record(row, id, len(encoded))
        dst.write_bytes(encoded)


def _drain_download[
    S: WriterBackend
](
    mut dst: WriterHandle[_Stream[S]], header: AlignmentHeader
) raises -> Optional[_Download]:
    dst._state[].check()
    if not dst._state[].backend.value().pending:
        return None
    var slot = dst._state[].backend.value().pending.take()
    try:
        slot.done.synchronize()
        var src = slot.source.take()
        var batch = BamBatchView(
            slot.host.data.as_span()[: src.num_bytes],
            slot.host.offsets.as_span()[: src.num_records + 1],
        )
        _write_framed(dst, header, batch)
    except err:
        # A previously accepted batch failed. Suppress partial index publication.
        dst._state[].failure = err.copy()
        raise err^
    return slot^


@fieldwise_init
struct _DeviceOutput[S: WriterBackend, w: MutOrigin](Movable):
    var writer: Pointer[AlignmentWriterHandle[Self.S], Self.w]
    var ctx: DeviceContext.Unknown

    def __enter__(mut self) -> _DeviceSink[Self.S, Self.w, origin_of(self)]:
        """Borrow a handle for writing records within this scope."""
        return _DeviceSink(Pointer(to=self))

    def __exit__(mut self) raises:
        """Finish pending output when the scope ends and propagate write
        failures.
        """
        self.writer[]._drain()

    def __exit__[E: Movable](mut self, err: E) -> Bool:
        """Attempt to finish pending output while preserving the original
        exception.
        """
        try:
            self.writer[]._drain()
        except:
            pass
        return False


@fieldwise_init
struct _DeviceSink[S: WriterBackend, w: MutOrigin, o: MutOrigin](Movable):
    var scope: Pointer[_DeviceOutput[Self.S, Self.w], Self.o]

    def write_raw(mut self, batch: DeviceBamBatch) raises:
        """Write encoded rows directly. The input format and reference
        dictionary must match the output.
        """
        self.scope[].writer[].write_raw(batch, self.scope[].ctx)

    def flush(mut self) raises:
        """Drain pending output and propagate errors before continuing."""
        self.scope[].writer[].flush()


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
        if not bgzf:
            raise Error("Integrated indexing requires BGZF output")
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
    """Write a BGZF-compressed BAM file using the supplied reference dictionary.

    Use write() to convert SAM or decoded records. Use write_raw() for
    compatible encoded BAM. For coordinate-sorted data, index=True requests
    a sidecar. Leave the with block to finish compression and report errors.

    ```mojo
    from blazeseq import SamReader, BamWriter

    var reader = SamReader("reads.sam")
    with BamWriter("reads.bam", reader.header()) as writer:
        while case .some(row) = reader.next_view():
            writer.write(row)
    ```
    """
    return _path(path, header, True, True, workers, level, index, index_format)


def SamWriter(
    path: String,
    header: AlignmentHeader,
    *,
    workers: Int = 1,
    level: Int = 6,
    index: Bool = False,
    index_format: IndexFormat = .auto,
) raises -> AlignmentWriter[FileWriter]:
    """Write SAM text, selecting BGZF for .gz and .bgz filenames.

    Use write() for format conversion. To preserve SAM fields from an
    encoded SAM input, use write_raw(). Normal scope exit reports deferred
    write failures.

    ```mojo
    from blazeseq import BamReader, SamWriter

    var reader = BamReader("reads.bam")
    with SamWriter("reads.sam", reader.header()) as writer:
        while case .some(row) = reader.next_view():
            writer.write(row)
    ```
    """
    return _path(
        path,
        header,
        False,
        path.endswith(".gz") or path.endswith(".bgz"),
        workers,
        level,
        index,
        index_format,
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
    """Open BGZF-compressed BAM at a filesystem path. For coordinate-sorted
    input, enable index to produce a BAI or CSI sidecar.

    Use the output path for the BAM data. Finish the scope successfully before
    opening the data and its index.
    """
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
    """Write BGZF-compressed BAM to a borrowed file. Finish the writer scope
    before reusing the still-open file.
    """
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
    """Append BGZF-compressed BAM to a byte list. Leave the writer scope to finish
    the compressed stream before reading it.
    """
    return AlignmentWriter(
        _Memory(Pointer(to=dst)), header, True, True, workers, level, None
    )


def SamWriter(
    path: Path,
    header: AlignmentHeader,
    *,
    workers: Int = 1,
    level: Int = 6,
    index: Bool = False,
    index_format: IndexFormat = .auto,
) raises -> AlignmentWriter[FileWriter]:
    """Open SAM at a filesystem path. Suffixes .gz and .bgz select BGZF
    compression. Indexing requires compressed, coordinate-sorted output.
    """
    return SamWriter(
        String(path),
        header,
        workers=workers,
        level=level,
        index=index,
        index_format=index_format,
    )


def SamWriter(
    mut dst: FileHandle,
    header: AlignmentHeader,
    *,
    workers: Int = 1,
    level: Int = 6,
    bgzf: Bool = False,
) raises -> AlignmentWriter[_BorrowedFile[origin_of(dst)]]:
    """Write SAM to a borrowed file. Enable bgzf for indexed output. The file
    remains open after writer completion.
    """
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
    """Write SAM into a borrowed byte list. Enable bgzf for compression and exit
    the scope before inspecting the final bytes.
    """
    return AlignmentWriter(
        _Memory(Pointer(to=dst)), header, False, bgzf, workers, level, None
    )
