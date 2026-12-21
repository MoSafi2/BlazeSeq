"""Streaming FASTQ with a single reusable input buffer."""

from blazeseq.errors import _report_diagnostic
from std.pathlib import Path
from max.gpu.host import DeviceContext
from blazeseq.fastq.device import _Layout, Full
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
from blazeseq.fastq.record_batch import FastqBatch, DEFAULT_BATCH_SIZE
from blazeseq.fastq.sources import BufferedSource
from blazeseq.io.compression import GzipReader
from blazeseq.io.readers import Reader, FileReader


def _validate_limits(
    capacity: Int, max_capacity: Int, batch_size: Int = DEFAULT_BATCH_SIZE
) raises:
    if capacity <= 0 or max_capacity < capacity or batch_size <= 0:
        raise Error("Invalid FASTQ capacity, maximum or batch size")


struct FastqReader[
    R: Reader = GzipReader[FileReader],
    *,
    check_ascii: Bool = False,
    check_quality: Bool = False,
](Movable):
    """Use FastqReader(path) or inject a Reader. Validation flags specialize code.
    """

    var src: BufferedSource[Self.R]
    var quality_schema: QualitySchema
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
        """Consume the supplied byte source. Supply decompressed bytes for an injected reader."""
        _validate_limits(capacity, max_capacity, batch_size)
        self.src = BufferedSource[Self.R](reader^, capacity, max_capacity)
        self.quality_schema = _parse_schema(schema)
        self._batch_size = batch_size

    def __init__(
        out self: FastqReader[
            GzipReader[FileReader],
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
        """Open a file and detect gzip from its contents. Opening can fail before the first read."""
        _validate_limits(capacity, max_capacity, batch_size)
        self = type_of(self)(
            GzipReader[FileReader](path, threads=threads),
            schema,
            capacity=capacity,
            max_capacity=max_capacity,
            batch_size=batch_size,
        )

    def device_batches[
        B: _Layout = Full[Encoding.raw]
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
        """Borrow this reader for two-slot pinned staging on the context stream.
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
        """Borrow the next row until the reader advances. Return None at clean EOF.

        Raises:
            ParseError: The input cannot be read or parsed.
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
        """Return an independent record or None at clean EOF.

        Raises:
            ParseError: The input cannot be read or parsed.
        """
        if case .some(row) = self.next_view():
            return FastqRecord(row)
        return None

    def read_into(mut self, mut record: FastqRecord) raises ParseError -> Bool:
        """Replace the destination on success. Return False at clean EOF.

        Raises:
            ParseError: The input cannot be read or parsed.
        """
        if case .some(row) = self.next_view():
            record.replace(row)
            return True
        return False

    def read_into(
        mut self, mut batch: FastqBatch, max_records: Optional[Int] = None
    ) raises ParseError -> Bool:
        """Commit a row at a time. Leave the old batch until a replacement is ready.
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
        """Read up to a positive record limit. Return a short final batch or None at EOF.

        Raises:
            ParseError: The input cannot be read or parsed.
        """
        var batch: FastqBatch
        try:
            # Keep large requests geometric and avoid reserving 4096 rows for tiny batches.
            var limit = max_records.or_else(self._batch_size)
            batch = FastqBatch(capacity=min(DEFAULT_BATCH_SIZE, max(0, limit)))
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
        """Iterate owned batches. Use next_batch() to propagate errors.
        """
        return _Batches(self.views(), max_records)

    def records(
        mut self,
    ) -> _Records[
        Self.R, Self.check_ascii, Self.check_quality, origin_of(self)
    ]:
        """Iterate owned records. Use next_record() to propagate errors.
        """
        return _Records(self.views())

    def views(
        mut self,
    ) -> _Views[Self.R, Self.check_ascii, Self.check_quality, origin_of(self)]:
        """Iterate borrowed rows. A fetch error prints a diagnostic and stops iteration.
        """
        return _Views(Pointer(to=self))


@fieldwise_init
struct _Views[R: Reader, a: Bool, q: Bool, o: MutOrigin](Movable):
    var src: Pointer[
        FastqReader[Self.R, check_ascii=Self.a, check_quality=Self.q],
        Self.o,
    ]

    def __iter__(var self) -> Self:
        return self^

    @inline(.always)
    def __next__(
        mut self,
    ) raises StopIteration -> FastqView[
        origin=type_of(self.src[].src.reader.view()).origin
    ]:
        try:
            if case .some(row) = self.src[].next_view():
                return row
        except err:
            _report_diagnostic(err)
        raise StopIteration()

    def enumerate(
        var self, start: Int = 0
    ) -> _Enumerate[Self.R, Self.a, Self.q, Self.o]:
        return _Enumerate(self^, start)

    def zip[
        B: Reader, x: Bool, y: Bool, p: MutOrigin
    ](var self, var other: _Views[B, x, y, p]) -> _Zip[
        Self.R, Self.a, Self.q, Self.o, B, x, y, p
    ]:
        return _Zip(self^, other^)


@fieldwise_init
struct _Enumerate[R: Reader, a: Bool, q: Bool, o: MutOrigin](Movable):
    var cursor: _Views[Self.R, Self.a, Self.q, Self.o]
    var index: Int

    def __iter__(var self) -> Self:
        return self^

    def __next__(
        mut self,
    ) raises StopIteration -> Tuple[Int, type_of(self.cursor.__next__())]:
        var i = self.index
        self.index += 1
        return i, self.cursor.__next__()


@fieldwise_init
struct _Zip[
    R: Reader,
    a: Bool,
    q: Bool,
    o: MutOrigin,
    B: Reader,
    x: Bool,
    y: Bool,
    p: MutOrigin,
](Movable):
    var left: _Views[Self.R, Self.a, Self.q, Self.o]
    var right: _Views[Self.B, Self.x, Self.y, Self.p]

    def __iter__(var self) -> Self:
        return self^

    def __next__(
        mut self,
    ) raises StopIteration -> Tuple[
        type_of(self.left.__next__()), type_of(self.right.__next__())
    ]:
        return self.left.__next__(), self.right.__next__()


@fieldwise_init
struct _Records[R: Reader, a: Bool, q: Bool, o: MutOrigin](
    IterableOwned, Iterator
):
    comptime Element = FastqRecord
    comptime IteratorOwnedType = Self
    var cursor: _Views[Self.R, Self.a, Self.q, Self.o]

    def __iter__(var self) -> Self:
        return self^

    def __next__(mut self) raises StopIteration -> FastqRecord:
        return FastqRecord(self.cursor.__next__())


@fieldwise_init
struct _Batches[R: Reader, a: Bool, q: Bool, o: MutOrigin](
    IterableOwned, Iterator
):
    comptime Element = FastqBatch
    comptime IteratorOwnedType = Self
    var cursor: _Views[Self.R, Self.a, Self.q, Self.o]
    var limit: Optional[Int]

    def __iter__(var self) -> Self:
        return self^

    def __next__(mut self) raises StopIteration -> FastqBatch:
        try:
            var batch = self.cursor.src[].next_batch(self.limit)
            if batch:
                return batch.take()
        except err:
            _report_diagnostic(err)
        raise StopIteration()
