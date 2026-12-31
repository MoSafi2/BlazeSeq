"""Sequential and indexed BAM input."""

from std.builtin.rebind import downcast
from std.pathlib import Path

from blazeseq.CONSTS import DEFAULT_CAPACITY, MAX_CAPACITY
from blazeseq.alignment import AlignmentHeader
from blazeseq.alignment.cursor import _Query, _QuerySource
from blazeseq.alignment.fields import BAM, _le32
from blazeseq.alignment.query import AlignmentQueryPlan, _PlanStorage
from blazeseq.alignment.reader import _AlignmentReader, _Checked, _IndexSource
from blazeseq.bam.decode import _BamBounds, _body_size
from blazeseq.errors import ParseError
from blazeseq.io.readers import _FileReader
from blazeseq.io import (
    BgzfBackend,
    BgzfDecoder,
    BufferedReader,
    ByteRange,
    Readable,
    Seekable,
    Tellable,
    VirtualOffset,
)
from blazeseq.io.bgzf import _BgzfSource, _indexed, _positioned
from blazeseq.sam.scan import add_header_line

from max.gpu.host import DeviceContext
from .device_reader import BamDeviceBatches
from .batch import _Batches
from .record import BamRecord, BamView

comptime BamQuery[
    R: Readable, o: MutOrigin, P: _PlanStorage = AlignmentQueryPlan
] where _indexed[R] = _Query[BamReader[R], o, P]
"""Indexed BAM traversal over a selected region. Read results in file order."""


struct BamReader[R: Readable = BgzfDecoder[]](
    Seekable where _indexed[R],
    Tellable where _positioned[R],
    _AlignmentReader,
    _IndexSource where _positioned[R],
    _QuerySource where _indexed[R],
):
    """Read native BAM records from BGZF input.

    For example, a row with an invalid CIGAR opcode can have valid field
    boundaries. Call `row.validate()` before accepting the entire row.

    Use `next_view()` to inspect one row before advancing. Encoded rows
    check field bounds and defer content checks to accessors. Use
    `decoded_batches()` for fully decoded rows or `device_batches()` for
    native BAM on a GPU. Each batch cursor takes ownership of the reader.

    ```mojo
    from blazeseq import BamReader

    var reader = BamReader("reads.bam", workers=4)
    while case .some(row) = reader.next_view():
        print(row.qname())
    ```
    """

    # Compile-time members
    comptime encoding = BAM
    """BAM binary encoding used by the shared alignment reader."""
    comptime Record = BamRecord
    """Owned encoded record returned by next_record()."""
    comptime Position = VirtualOffset
    """BGZF virtual offset of a record boundary."""
    comptime _Source = downcast[Self.R, _BgzfSource]
    comptime _HeaderOrigin[o: MutOrigin] = origin_of(
        Span[Self, o]()[0]._header._bytes[0],
        Span[Self, o]()[0]._header._locations[0],
    )
    comptime _Row[o: MutOrigin] = BamView[
        type_of(Span[Self, o]()[0]._buffer.view()).origin,
        Self._HeaderOrigin[o],
    ]

    # Fields
    var _buffer: BufferedReader[Self.R]
    var _header: AlignmentHeader
    var _maximum: Int
    var _number: Int
    var _failed: Bool
    var _first: VirtualOffset
    var _header_end: VirtualOffset
    var _batch_workers: Int

    # Lifecycle methods
    def __init__[
        S: Readable
    ](
        out self: BamReader[BgzfDecoder[S]],
        var source: S,
        *,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
        max_header_bytes: Int = MAX_CAPACITY,
        backend: BgzfBackend = .auto,
        workers: Int = 1,
    ) raises:
        """Read BGZF-compressed BAM from a byte source.

        Args:
            source: Readable supplying compressed BAM data.
            capacity: Initial decoded buffer size in bytes.
            max_capacity: Maximum BAM record body size in bytes.
            max_header_bytes: Header limit including the reference dictionary.
            backend: BGZF decoder choice. Automatic selection prefers libdeflate.
            workers: Compute budget including the caller, from 1 to 64.
                Parallel BGZF input uses one additional feeder thread.

        Raises:
            On invalid limits, decoder initialization failure or header errors.
        """
        self = type_of(self)(
            decoded=BgzfDecoder(source^, backend=backend, workers=workers),
            capacity=capacity,
            max_capacity=max_capacity,
            max_header_bytes=max_header_bytes,
        )

    def __init__(
        out self,
        *,
        var decoded: Self.R,
        workers: Int = 1,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
        max_header_bytes: Int = MAX_CAPACITY,
    ) raises:
        """Read an already decompressed BAM stream including the header.

        Args:
            decoded: Byte source positioned at the BAM magic bytes.
            workers: Decoded batch worker budget from 1 to 64. A BGZF
                source supplies its own worker count.
            capacity: Initial input buffer size in bytes.
            max_capacity: Maximum BAM record body size in bytes.
            max_header_bytes: Header limit including the reference dictionary.

        Raises:
            Error: Invalid capacities, worker count or input header.
        """
        if (
            capacity <= 0
            or max_capacity < capacity
            or max_capacity < 32
            or max_header_bytes < 12
        ):
            raise Error("Invalid BAM capacity")
        if workers < 1 or workers > 64:
            raise Error("Expected 1 to 64 batch workers")
        comptime if conforms_to(Self.R, _BgzfSource):
            self._batch_workers = decoded.workers()
        else:
            self._batch_workers = workers
        self._buffer = BufferedReader(decoded^, capacity)
        self._header = AlignmentHeader()
        self._header._sam = False
        self._maximum = max_capacity
        self._number = 0
        self._failed = False
        self._first = VirtualOffset(0)
        self._header_end = VirtualOffset(0)
        self._read_header(max_header_bytes)
        comptime if _positioned[Self.R]:
            self._first = self.tell()
            self._header_end = self._buffer.source._after_header(
                len(self._buffer)
            )

    def __init__(
        out self: BamReader[BgzfDecoder[]],
        path: String,
        *,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
        max_header_bytes: Int = MAX_CAPACITY,
        backend: BgzfBackend = .auto,
        workers: Int = 1,
    ) raises:
        """Open a BAM path and validate its header before reading records.

        Args:
            path: Path to the BAM input.
            capacity: Initial decoded buffer size in bytes.
            max_capacity: Maximum BAM record body size in bytes.
            max_header_bytes: Header limit including the reference dictionary.
            backend: BGZF decoder choice. Automatic selection prefers libdeflate.
            workers: Compute budget including the caller, from 1 to 64.
                Parallel BGZF input uses one additional feeder thread.

        Raises:
            On invalid limits, decoder initialization failure or header errors.
        """
        self = type_of(self)(
            _FileReader(Path(path)),
            capacity=capacity,
            max_capacity=max_capacity,
            max_header_bytes=max_header_bytes,
            backend=backend,
            workers=workers,
        )

    def __init__(
        out self: BamReader[BgzfDecoder[]],
        var file: FileHandle,
        *,
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = MAX_CAPACITY,
        max_header_bytes: Int = MAX_CAPACITY,
        backend: BgzfBackend = .auto,
        workers: Int = 1,
    ) raises:
        """Take ownership of a file positioned at the start of BGZF-compressed BAM.
        """
        self = type_of(self)(
            _FileReader(file^),
            capacity=capacity,
            max_capacity=max_capacity,
            max_header_bytes=max_header_bytes,
            backend=backend,
            workers=workers,
        )

    # Trait implementations
    def _first_offset(self) -> VirtualOffset:
        return self._first

    def tell(self) -> VirtualOffset where _positioned[Self.R]:
        """Return the next BAM record position, accounting for unread bytes."""
        return self._buffer.source._tell(len(self._buffer))

    def _input(
        ref self,
    ) -> ref[self] BufferedReader[Self._Source] where _indexed[Self.R]:
        return self._buffer

    def seek(mut self, position: VirtualOffset) raises where _indexed[Self.R]:
        """Resume at a saved record boundary. Diagnostic counts restart here."""
        if (
            position.packed < self._first.packed
            and position != self._header_end
        ):
            raise Error("Cannot seek into the BAM header")
        self._failed = True
        self._buffer._after_seek(0)
        self._buffer.source.seek(rebind[Self.R.Position](position))
        self._number = 0
        self._failed = False

    def header(ref[_] self) -> ref[self] AlignmentHeader:
        """Borrow the header and ordered reference dictionary."""
        return self._header

    @inline(.always)
    def _next_view[
        decoded: Bool, o: MutOrigin
    ](
        ref[o] self, mut checked: _Checked[decoded]
    ) raises ParseError -> Optional[Self._Row[o]]:
        var pos = Int64(self._buffer.stream_position())
        if self._failed:
            raise ParseError(
                "BAM reader stopped after an earlier failure",
                self._number + 1,
                0,
                pos,
            )
        self._failed = True
        try:
            guard case .some(data) = self._next_body() else:
                self._failed = False
                return None
            var bounds = _BamBounds.scan(data)
            var names, locations = self._header._dictionary()
            var row = Self._Row[o](
                data,
                bounds,
                locations,
                names,
            )
            comptime if decoded:
                checked = row._checked_layout()
            self._number += 1
            self._failed = False
            return row
        except e:
            raise ParseError(String(e), self._number + 1, 0, pos)

    # Public methods
    def workers(self) -> Int where conforms_to(Self.R, _BgzfSource):
        """Return the compute budget including the caller."""
        return self._buffer.source.workers()

    def backend(self) -> BgzfBackend where conforms_to(Self.R, _BgzfSource):
        """Report the resolved BGZF decoder.

        Returns:
            The active libdeflate or zlib backend.
        """
        return self._buffer.source.backend()

    def has_more(self) -> Bool:
        """Check for possible input. Use next_view() to confirm clean EOF."""
        return not self._failed and (
            len(self._buffer) > 0 or not self._buffer.is_eof()
        )

    def missing_eof_marker(self) -> Bool where conforms_to(Self.R, _BgzfSource):
        """Report clean exhaustion without a terminal empty BGZF member. Check
        after reading to EOF. False earlier cannot confirm a terminator. Decode
        errors propagate separately.
        """
        return not self._failed and self._buffer.source.missing_eof_marker()

    def batches(
        var self, *, max_records: Int = 4096
    ) raises -> _Batches[Self.R, False]:
        """Consume this reader for ordered, retainable native BAM windows.

        max_records is an upper bound. Rows borrow their batch. Holding batches
        keeps their windows alive outside the idle window cache. For independent
        decoded fields use decoded_batches().

        ```mojo
        from blazeseq import BamReader

        var reader = BamReader("reads.bam")
        var batches = reader^.batches(max_records=1024)
        while case .some(batch) = batches.next_batch():
            print(len(batch))
        ```
        """
        return _Batches[Self.R, False](self^, max_records)

    def decoded_batches(
        var self, *, max_records: Int = 4096
    ) raises -> _Batches[Self.R, True]:
        """Consume the remaining input as validated, decoded batches in file
        order. Retain the batch to keep its borrowed rows available.
        """
        return _Batches[Self.R, True](self^, max_records)

    def device_batches(
        var self,
        ctx: DeviceContext,
        *,
        pinned_bytes: Int = 32 * 1024 * 1024,
        max_records: Int = 65536,
        gpu_framing: Bool = False,
    ) raises -> BamDeviceBatches[Self.R, ctx.target]:
        """Consume the reader and upload native BAM bytes and record offsets.

        Use `reader^.device_batches(ctx)` for a named reader. Access its header
        through the stream. Field validation stays deferred.

        Args:
            ctx: Context whose stream orders uploads and kernel launches.
            pinned_bytes: Host memory shared by two slots, including metadata.
            max_records: Positive upper bound on the number of records per batch.
            gpu_framing: Discover record boundaries on device. BGZF decompression
                still runs on the CPU. The default finds boundaries on the CPU.

        Returns:
            A cursor. Use `next_batch()` for independent ownership, or
            `read_into(dst)` to reuse buffers on the same stream.

        Raises:
            Error: Setup fails or the staging limits are invalid.

        ```mojo
        from blazeseq import BamReader
        from max.gpu.host import DeviceContext

        with DeviceContext() as ctx:
            var stream = BamReader("reads.bam").device_batches(ctx)
            while case .some(batch) = stream.next_batch():
                var host = batch.copy_to_host(ctx)
                print(len(host.view()))
        ```
        """
        return BamDeviceBatches[Self.R, ctx.target](
            self^.batches(max_records=max_records),
            ctx,
            pinned_bytes,
            max_records,
            gpu_framing,
        )

    # Private helpers
    @inline(.never)
    def _refill(mut self, n: Int, limit: Int) raises:
        # Keep only the incomplete word or body. Grow geometrically, as bytes
        # arrive, so an untrusted size prefix cannot force a large allocation.
        while len(self._buffer) < n:
            if self._buffer.is_eof():
                raise Error("Truncated BAM input")
            if len(self._buffer) == self._buffer.capacity():
                self._buffer.grow_buffer(self._buffer.capacity(), limit)
            _ = self._buffer.compact_and_fill()

    @inline(.always)
    def _ensure(mut self, n: Int, limit: Int) raises:
        if n > limit:
            raise Error("BAM field exceeds capacity")
        if len(self._buffer) < n:
            self._refill(n, limit)

    @inline(.always)
    def _word(mut self) raises -> Int:
        self._ensure(4, 4)
        return _le32(self._buffer.take(4), 0)

    def _read_header(mut self, limit: Int) raises:
        if self._word() != 0x014D4142:
            raise Error("Invalid BAM magic")
        var size = self._word()
        self._ensure(size, limit - 12)
        var text = self._buffer.take(size)
        self._header._bytes.extend(text)
        self._header._text_end = size
        var i = 0
        # Only trailing NULs are padding. Never treat an embedded NUL
        # as a line separator or silently drop a suffix of the dictionary.
        var end_text = size
        while end_text and not text[end_text - 1]:
            end_text -= 1
        while i < end_text:
            var j = i
            while j < end_text and text[j] != 10:
                if not text[j]:
                    raise Error("Nonterminal BAM header padding")
                j += 1
            var end = j
            if end > i and text[end - 1] == 13:
                end -= 1
            if end > i:
                add_header_line(self._header, text[i:end], i)
            i = j + 1
        var count = self._word()
        var has_sq = self._header.reference_count() > 0
        if (has_sq and count != self._header.reference_count()) or count > (
            limit - size - 12
        ) // 10:
            raise Error("Invalid BAM reference count")
        for idx in range(count):
            var length = self._word()
            if (
                length < 2
                or length > limit - self._buffer.stream_position() - 4
            ):
                raise Error("Invalid BAM reference name length")
            self._ensure(length, limit)
            var data = self._buffer.take(length)
            if data[length - 1] != 0:
                raise Error("Unterminated BAM reference name")
            for c in data[: length - 1]:
                if c < 33 or c > 126:
                    raise Error("Invalid BAM reference name")
            var name = StringSpan(unsafe_from_utf8=data[: length - 1])
            var start = len(self._header._bytes)
            if has_sq:
                if self._header.reference(idx).value().name != name:
                    raise Error("Conflicting BAM reference dictionaries")
            else:
                self._header._bytes.extend(name.as_bytes())
            var bases = self._word()
            if has_sq:
                if self._header.lengths[idx] != bases:
                    raise Error("Conflicting BAM reference dictionaries")
            else:
                self._header._add_reference(
                    ByteRange(start, start + length - 1), bases
                )

    @inline(.always)
    def _next_body(mut self) raises -> Optional[type_of(self._buffer.view())]:
        """Frame one contiguous body. Only EOF before a length is clean."""
        if not len(self._buffer):
            if self._buffer.is_eof() or not self._buffer.compact_and_fill():
                return None
        var size = _body_size(self._word(), self._maximum)
        # Consume the prefix separately so a body exactly at the limit fits.
        if len(self._buffer) < size:
            self._refill(size, self._maximum)
        return self._buffer.take(size)
