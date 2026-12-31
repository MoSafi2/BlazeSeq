"""Streaming FASTQ with a single reusable input buffer."""

from blazeseq.errors import _report_diagnostic
from std.pathlib import Path
from max.gpu.host import DeviceContext
from blazeseq.fastq.device import _Layout
from blazeseq.fastq.packed import Encoding
from blazeseq.fastq.device_reader import DeviceBatches
from blazeseq.CONSTS import DEFAULT_CAPACITY, FASTQ_MAX_CAPACITY
from blazeseq.errors import ParseError, FastxErrorCode
from blazeseq.fastq.quality_schema import QualitySchema, _parse_schema
from blazeseq.fastq.record import (
    FastqView,
    FastqRecord,
    Validator,
    _from_record,
)
from blazeseq.fastq.record_batch import Fastq, FastqBatch, DEFAULT_BATCH_SIZE
from blazeseq.fastq.sources import BufferedSource
from blazeseq.io.compression import GzipDecoder
from blazeseq.io.readers import Readable


def _validate_limits(
    capacity: Int, max_capacity: Int, batch_size: Int = DEFAULT_BATCH_SIZE
) raises:
    if capacity <= 0 or max_capacity < capacity or batch_size <= 0:
        raise Error(
            "Invalid FASTQ capacity, maximum or batch size. "
            "Require 0 < capacity <= max_capacity and batch_size > 0."
        )


struct FastqReader[
    R: Readable = GzipDecoder[],
    *,
    check_ascii: Bool = False,
    check_quality: Bool = False,
](Movable):
    """Stream FASTQ as borrowed views, owned records or batches.

    Use `next_view()` to inspect one read at a time. Choose `next_record()`
    to keep a read, or `read_into()` to reuse storage. Checked calls raise
    on failure. A `for` loop over `views()` or `records()` prints a diagnostic
    and stops instead. Use `device_batches()` to upload selected columns.

    Parameters:
        R: Byte source. Paths use a reader for plain or gzip input.
        check_ascii: Check the input character set during parsing.
        check_quality: Check quality bytes against the chosen schema.

    ```mojo
    from blazeseq import FastqReader

    var reader = FastqReader("reads.fastq.gz")
    while case .some(read) = reader.next_view():
        print(read.id(), len(read))
    ```
    """

    var src: BufferedSource[Self.R]
    """Buffered input and parse state shared by all cursor modes."""
    var quality_schema: QualitySchema
    """Quality encoding and permitted byte range for this stream."""
    var _batch_size: Int

    def __init__(
        out self,
        var reader: Self.R,
        schema: String = "generic",
        *,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = FASTQ_MAX_CAPACITY,
        batch_size: Int = DEFAULT_BATCH_SIZE,
    ) raises:
        """Take ownership of an input reader and start at its current position.

        Select the schema from the input’s provenance. Enable `check_quality`
        to reject out-of-range bytes during reading.

        Args:
            reader: Byte source already prepared for FASTQ parsing.
            schema: Quality encoding. Unknown names warn and use generic Phred+33.
            capacity: Initial input buffer size in bytes.
            max_capacity: Upper bound on input buffer growth in bytes.
            batch_size: Default record limit for CPU and device batches.

        Raises:
            Error: The buffer or batch limits are invalid.
        """
        _validate_limits(capacity, max_capacity, batch_size)
        self.src = BufferedSource[Self.R](reader^, capacity, max_capacity)
        self.quality_schema = _parse_schema(schema)
        self._batch_size = batch_size

    def __init__(
        out self: FastqReader[
            GzipDecoder[],
            check_ascii=Self.check_ascii,
            check_quality=Self.check_quality,
        ],
        path: String,
        *,
        threads: Int = 1,
        schema: String = "generic",
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = FASTQ_MAX_CAPACITY,
        batch_size: Int = DEFAULT_BATCH_SIZE,
    ) raises:
        """Open a plain or gzip FASTQ file. Records are parsed on demand.

        Select the schema from the input’s provenance. Enable `check_quality`
        to reject out-of-range bytes during reading.

        Args:
            path: Input file to open.
            threads: Decompression worker setting for gzip input.
            schema: Quality encoding. Unknown names warn and use generic Phred+33.
            capacity: Initial buffer size in bytes.
            max_capacity: Largest allowed buffer in bytes, at least `capacity`.
            batch_size: Positive record limit used unless a call overrides it.

        Raises:
            Error: Opening the input fails or a setting is invalid.
        """
        _validate_limits(capacity, max_capacity, batch_size)
        self = type_of(self)(
            GzipDecoder(path, threads=threads),
            schema,
            capacity=capacity,
            max_capacity=max_capacity,
            batch_size=batch_size,
        )

    def __init__(
        out self: FastqReader[
            GzipDecoder[],
            check_ascii=Self.check_ascii,
            check_quality=Self.check_quality,
        ],
        var file: FileHandle,
        *,
        threads: Int = 1,
        schema: String = "generic",
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = FASTQ_MAX_CAPACITY,
        batch_size: Int = DEFAULT_BATCH_SIZE,
    ) raises:
        """Take ownership and detect plain or gzip input at the current position.
        """
        _validate_limits(capacity, max_capacity, batch_size)
        self = type_of(self)(
            GzipDecoder(file^, threads=threads),
            schema,
            capacity=capacity,
            max_capacity=max_capacity,
            batch_size=batch_size,
        )

    def device_batches[
        B: _Layout = Fastq[Encoding.raw]
    ](
        mut self,
        ctx: DeviceContext,
        *,
        pinned_bytes: Int = 32 * 1024 * 1024,
        max_records: Optional[Int] = None,
    ) raises -> DeviceBatches[
        B,
        Self.R,
        type_of(self.src.reader._storage.unsafe_span()).origin,
    ]:
        """Borrow the reader to upload FASTQ columns on the context stream.

        Parameters:
            B: Select Seq, Qual, Both or Fastq. The default transfers complete
                raw reads. Packed DNA requires the selected encoding’s alphabet.

        Args:
            ctx: Device context for uploads and subsequent kernels.
            pinned_bytes: Total pinned host budget shared by the staging slots.
            max_records: Upper bound per batch. Defaults to the reader limit.

        Returns:
            A cursor with checked `next_batch()` and `read_into()` operations.
            Finish using a device batch before refilling it.

        Raises:
            Error: Invalid staging settings or device setup failed.

        ```mojo
        from blazeseq import FastqReader, Seq, Encoding
        from max.gpu.host import DeviceContext

        var reader = FastqReader("reads.fastq")
        with DeviceContext() as ctx:
            var batches = reader.device_batches[Seq[Encoding.dna2n]](ctx)
            while case .some(batch) = batches.next_batch():
                print(len(batch), batch.seq_len)
            ctx.synchronize()
        ```
        """
        # Narrow the source borrow to its owned buffer interior. A plain
        # pointer to self.src allows a second advance with pending offsets.
        # This origin expires on reader mutation or move. No buffer address
        # is retained across compaction or growth through the adapter.
        comptime storage = type_of(
            self.src.reader._storage.unsafe_span()
        ).origin
        return DeviceBatches[B, Self.R, storage](
            Pointer(to=self.src).unsafe_origin_cast[storage](),
            ctx,
            pinned_bytes,
            max_records.or_else(self._batch_size),
            self.quality_schema,
            Self.check_ascii,
            Self.check_quality,
        )

    @inline(.always)
    def next_view(
        mut self,
    ) raises ParseError -> Optional[
        FastqView[origin=type_of(self.src.reader.view()).origin]
    ]:
        """Borrow the next read without copying its fields.

        Finish using the view before advancing the reader. Choose
        `next_record()` if the read must survive another call.

        Returns:
            A view into the input buffer, or None at clean EOF.

        Raises:
            ParseError: Input, record structure or enabled validation failed.

        ```mojo
        from blazeseq import FastqReader

        var reader = FastqReader("reads.fastq")
        if case .some(read) = reader.next_view():
            print(read.id(), read.sequence())
        ```
        """
        if case .some(offsets) = self.src.scan():
            var pos = self.src.reader.stream_position()
            var data = self.src.reader.take(offsets.record_end + 1)
            var row = _from_record(
                data,
                offsets.seq_start,
                offsets.qual_start,
                offsets._bases,
                self.quality_schema.OFFSET,
                self.quality_schema.is_solexa,
            )
            comptime if Self.check_ascii or Self.check_quality:
                var validator = Validator(
                    Self.check_ascii, Self.check_quality, self.quality_schema
                )
                var code = validator._validate(row)
                if code != FastxErrorCode.OK:
                    self.src.failed = True
                    raise ParseError(
                        code.message(),
                        self.src.number + 1,
                        4 * self.src.number + 1,
                        Int64(pos),
                    )
            self.src.number += 1
            return row
        return None

    def next_record(mut self) raises ParseError -> Optional[FastqRecord]:
        """Copy the next read into an independent record.

        Returns:
            An owned record that survives reader reuse, or None at clean EOF.

        Raises:
            ParseError: Reading or validating the next record failed.

        ```mojo
        from blazeseq import FastqReader

        var reader = FastqReader("reads.fastq")
        var first = reader.next_record()
        _ = reader.next_record()
        if first:
            print(first.value().id())
        ```
        """
        if case .some(row) = self.next_view():
            return FastqRecord(row)
        return None

    def read_into(mut self, mut record: FastqRecord) raises ParseError -> Bool:
        """Replace the supplied record, reusing its storage.

        Use next_record() to retain more than one record.

        Args:
            record: Destination whose previous fields may be overwritten.

        Returns:
            True after replacement. False at EOF leaves the record intact.

        Raises:
            ParseError: Input or validation failed before the next record was ready.

        ```mojo
        from blazeseq import FastqReader, FastqRecord

        var reader = FastqReader("reads.fq")
        var record = FastqRecord()
        while reader.read_into(record):
            print(record.id(), len(record))
        ```
        """
        if case .some(row) = self.next_view():
            record.replace(row)
            return True
        return False

    def read_into(
        mut self, mut batch: FastqBatch, max_records: Optional[Int] = None
    ) raises ParseError -> Bool:
        """Refill a batch without allocating a new owner.

        Args:
            batch: Destination. Release borrowed rows before refilling it.
            max_records: Positive row limit. Defaults to the reader batch size.

        Returns:
            True for any nonempty batch, including a short final batch.
            False at clean EOF leaves the previous batch intact.

        Raises:
            ParseError: Invalid limit or input failure. Rows already added
                during this call remain in the batch.

        ```mojo
        from blazeseq import FastqReader, FastqBatch

        var reader = FastqReader("reads.fastq")
        var batch = FastqBatch()
        while reader.read_into(batch, max_records=1024):
            print(len(batch), batch.seq_len())
        ```
        """
        var limit = max_records.or_else(self._batch_size)
        if limit <= 0:
            raise self.src.error("Expected a positive record limit")
        var count = 0
        while count < limit:
            if case .some(row) = self.next_view():
                if not count:
                    batch.clear()
                    batch._quality_offset = row._phred_offset
                try:
                    batch.add(row)
                except e:
                    raise ParseError(String(e), self.src.number)
                count += 1
            else:
                break
        return count > 0

    def next_batch(
        mut self, max_records: Optional[Int] = None
    ) raises ParseError -> Optional[FastqBatch]:
        """Read up to `max_records` rows into a new owned batch.

        Use `read_into()` to reuse allocations between batches.

        Args:
            max_records: Positive row limit. Defaults to the reader batch size.

        Returns:
            A nonempty batch, possibly short, or None at clean EOF.

        Raises:
            ParseError: Invalid limit, allocation or input failure.
        """
        var batch: FastqBatch
        try:
            # Start small for short inputs. Use observed row count as a hint,
            # capped at 25 MiB with the default column widths.
            var limit = max_records.or_else(self._batch_size)
            var hint = min(65536, max(DEFAULT_BATCH_SIZE, self.src.number))
            batch = FastqBatch(capacity=min(hint, max(0, limit)))
        except e:
            raise self.src.error(String(e))
        if self.read_into(batch, max_records):
            return batch^
        return None

    def batches(
        mut self, max_records: Optional[Int] = None
    ) -> _Batches[
        Self.R, Self.check_ascii, Self.check_quality, origin_of(self)
    ]:
        """Borrow the reader for batches of at most `max_records` reads.

        Ordinary iteration reports errors to stderr and stops. Use the
        cursor’s checked calls to handle a parsing failure yourself.

        Args:
            max_records: Positive row limit. Defaults to the reader batch size.

        Returns:
            A cursor whose next_batch() returns an owned batch or None at
            clean EOF. Use read_into(batch) to reuse an existing allocation.

        ```mojo
        from blazeseq import FastqReader

        var reader = FastqReader("reads.fastq")
        var batches = reader.batches(max_records=4096)
        while case .some(batch) = batches.next_batch():
            print(batch[0].id(), len(batch))
        ```
        """
        return _Batches(self.views(), max_records)

    def records(
        mut self,
    ) -> _Records[
        Self.R, Self.check_ascii, Self.check_quality, origin_of(self)
    ]:
        """Iterate independent records. The loop reports errors and stops.

        Use next_record() to distinguish a failure from EOF.

        Returns:
            A cursor yielding owned reads that survive subsequent advances.
        """
        return _Records(self.views())

    def views(
        mut self,
    ) -> _Views[Self.R, Self.check_ascii, Self.check_quality, origin_of(self)]:
        """Iterate borrowed reads. Use each before advancing.

        The loop reports a diagnostic and stops on failure. Use next_view()
        to propagate errors.

        Returns:
            A cursor over the remaining reads without copying their fields.
        """
        return _Views(Pointer(to=self))


@fieldwise_init
struct _Views[R: Readable, a: Bool, q: Bool, o: MutOrigin](Movable):
    var src: Pointer[
        FastqReader[Self.R, check_ascii=Self.a, check_quality=Self.q],
        Self.o,
    ]

    def __iter__(var self) -> Self:
        """Continue from the current reader position."""
        return self^

    @inline(.always)
    def __next__(
        mut self,
    ) raises StopIteration -> FastqView[
        origin=type_of(self.src[].src.reader.view()).origin
    ]:
        """Return the next borrowed view or stop after EOF or a diagnostic.
        Use next_view() to propagate errors.
        """
        try:
            if case .some(row) = self.src[].next_view():
                return row
        except err:
            _report_diagnostic(err)
        raise StopIteration()

    def enumerate(
        var self, start: Int = 0
    ) -> _Enumerate[Self.R, Self.a, Self.q, Self.o]:
        """Pair each view with a counter beginning at start. Read the view
        before advancing.
        """
        return _Enumerate(self^, start)

    def zip[
        B: Readable, x: Bool, y: Bool, p: MutOrigin
    ](var self, var other: _Views[B, x, y, p]) -> _Zip[
        Self.R, Self.a, Self.q, Self.o, B, x, y, p
    ]:
        """Advance both streams in lockstep. Stop at the shorter input. Use
        PairedFastqReader to check for unequal lengths.
        """
        return _Zip(self^, other^)


@fieldwise_init
struct _Enumerate[R: Readable, a: Bool, q: Bool, o: MutOrigin](Movable):
    var cursor: _Views[Self.R, Self.a, Self.q, Self.o]
    var index: Int

    def __iter__(var self) -> Self:
        """Iterate from the current cursor position."""
        return self^

    def __next__(
        mut self,
    ) raises StopIteration -> Tuple[Int, type_of(self.cursor.__next__())]:
        """Return the next index and borrowed read or raise StopIteration at
        the end.
        """
        var i = self.index
        self.index += 1
        return i, self.cursor.__next__()


@fieldwise_init
struct _Zip[
    R: Readable,
    a: Bool,
    q: Bool,
    o: MutOrigin,
    B: Readable,
    x: Bool,
    y: Bool,
    p: MutOrigin,
](Movable):
    var left: _Views[Self.R, Self.a, Self.q, Self.o]
    var right: _Views[Self.B, Self.x, Self.y, Self.p]

    def __iter__(var self) -> Self:
        """Iterate from the current cursor position."""
        return self^

    def __next__(
        mut self,
    ) raises StopIteration -> Tuple[
        type_of(self.left.__next__()), type_of(self.right.__next__())
    ]:
        """Return the next pair of items from the two cursors or raise
        StopIteration at the end.
        """
        return self.left.__next__(), self.right.__next__()


@fieldwise_init
struct _Records[R: Readable, a: Bool, q: Bool, o: MutOrigin](
    IterableOwned, Iterator
):
    comptime Element = FastqRecord
    comptime IteratorOwnedType = Self
    var cursor: _Views[Self.R, Self.a, Self.q, Self.o]

    def __iter__(var self) -> Self:
        """Continue from the current reader position."""
        return self^

    def __next__(mut self) raises StopIteration -> FastqRecord:
        """Return the next owned record or stop after EOF or a diagnostic.
        Use next_record() to propagate errors.
        """
        return FastqRecord(self.cursor.__next__())


@fieldwise_init
struct _Batches[R: Readable, a: Bool, q: Bool, o: MutOrigin](
    IterableOwned, Iterator
):
    comptime Element = FastqBatch
    comptime IteratorOwnedType = Self
    var cursor: _Views[Self.R, Self.a, Self.q, Self.o]
    var limit: Optional[Int]

    def __iter__(var self) -> Self:
        """Iterate from the current cursor position."""
        return self^

    def next_batch(mut self) raises ParseError -> Optional[FastqBatch]:
        """Read an owned batch up to this cursor’s row limit.

        A short final batch is still returned. None means clean EOF. Parsing
        failures raise ParseError. Use read_into() to reuse a batch.
        """
        return self.cursor.src[].next_batch(self.limit)

    def read_into(mut self, mut dst: FastqBatch) raises ParseError -> Bool:
        """Reuse dst up to the cursor’s row limit. Finish borrowed access first.
        True includes a short final batch. False at EOF leaves old rows in dst.
        """
        return self.cursor.src[].read_into(dst, self.limit)

    def __next__(mut self) raises StopIteration -> FastqBatch:
        """Yield a batch or stop at EOF. Iteration reports errors and stops. Call
        `next_batch()` to handle errors yourself.
        """
        try:
            var batch = self.next_batch()
            if batch:
                return batch.take()
        except err:
            _report_diagnostic(err)
        raise StopIteration()
