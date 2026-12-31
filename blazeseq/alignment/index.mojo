"""BAI and CSI construction, loading and planning for BGZF alignments."""

from std.pathlib import Path

from blazeseq.alignment.binning import IndexMetadata, _Bin, _Reference
from blazeseq.alignment.fields import _le32
from blazeseq.alignment.header import AlignmentHeader
from blazeseq.alignment.query import (
    AlignmentQueryPlan,
    _Chunk,
    _PlannedChunk,
    _QueryMode,
    _ResolvedRegion,
    _merge,
)
from blazeseq.alignment.record import Alignment
from blazeseq.features import Interval, Region
from blazeseq.io import BgzfReader, FileReader, VirtualOffset, read_into_span

from .reader import _IndexSource


enum IndexFormat(Equatable, TrivialRegisterPassable):
    """Select the binning scheme independently of the alignment encoding."""

    case auto
    """Use BAI if all declared references fit, otherwise CSI."""
    case bai
    """Require BAI with its fixed 2^29-base coordinate limit."""
    case csi
    """Build CSI with a 14-bit minimum shift and depth set by the dictionary."""


struct Index(Movable, Sized):
    """Locate alignments by reference and range using a BAI or CSI index.

    Use `Index.discover(path)` to look beside an alignment file,
    `Index(index_path)` for an explicit sidecar, or `Index.build(path)`
    to scan a coordinate-sorted input. Building returns an in-memory
    index. Call `write()` to save it.

    Keep the index paired with the file it describes. A matching set of
    reference names alone cannot establish that byte offsets still match.

    ```mojo
    from blazeseq import BamReader, Index

    var reader = BamReader("reads.bam")
    var index = Index("reads.bam.bai")
    var hits = reader.query(index, "chr1", 0, 100)
    while case .some(row) = hits.next_view():
        print(row.qname())
    ```
    """

    # Fields
    var _refs: List[_Reference]
    var _shift: Int
    var _depth: Int
    var _last: UInt64
    var _csi: Bool
    var _sam: Optional[Bool]  # Sidecars do not encode the alignment format.
    var _unplaced: Optional[UInt64]

    # Lifecycle methods
    def __init__(out self, *, _csi: Bool):
        """Initialize empty index storage for CSI or BAI according to the
        supplied flag.
        """
        self._csi = _csi
        self._sam = None
        self._shift = 14
        self._depth = 5
        self._last = 0
        self._refs = List[_Reference]()
        self._unplaced = None

    def __init__(
        out self, path: String, *, max_bytes: Int = 512 * 1024 * 1024
    ) raises:
        """Load a raw or BGZF-wrapped sidecar with bounded decoded size. Pass the
        index path, or use `discover()` with the data path.
        """
        var data = _read_index(path, max_bytes)
        self = Self(Span(data))

    def __init__(out self, data: Span[Byte, _]) raises:
        """Parse raw CSI or BAI bytes without retaining the source. Use the path
        overload for a BGZF-wrapped sidecar.
        """
        var c = _Cursor(data, 0)
        var magic = c.word()
        self = Self(_csi=magic == 0x01495343)
        if self._csi:
            self._shift = c.word()
            self._depth = c.word()
            if self._depth > 10 or self._shift + 3 * self._depth > 62:
                raise Error("Unsupported CSI binning parameters")
            var skip = c.count(1)
            c.pos += skip
        elif magic != 0x01494142:
            raise Error("Expected BAI or CSI index")
        var count = c.count(4 if self._csi else 8)
        var bin_count = ((1 << (3 * (self._depth + 1))) - 1) // 7
        for _ in range(count):
            var bins = List[_Bin]()
            var chunks = List[_Chunk]()
            var offsets = List[UInt64]()
            var metadata = Optional[IndexMetadata](None)
            var by_number = Dict[Int, UInt64]()
            var n = c.count(16 if self._csi else 8)
            for _ in range(n):
                var number = c.word()
                var lower = c.offset() if self._csi else UInt64(0)
                if by_number.insert(number, lower):
                    raise Error("Duplicate alignment index bin")
                var m = c.count(16)
                if number == bin_count + 1:
                    if m != 2:
                        raise Error("Invalid alignment index metadata")
                    var begin = VirtualOffset(c.offset())
                    var limit = VirtualOffset(c.offset())
                    if limit.packed < begin.packed:
                        raise Error("Reversed alignment index metadata range")
                    var mapped = c.offset()
                    var unmapped = c.offset()
                    metadata = IndexMetadata(begin, limit, mapped, unmapped)
                    continue
                if number >= bin_count:
                    raise Error("Invalid alignment index bin")
                var first = len(chunks)
                for _ in range(m):
                    var start = c.offset()
                    var end = c.offset()
                    if end <= start:
                        raise Error("Invalid alignment index chunk")
                    chunks.append(_Chunk(start, end))
                    self._last = max(self._last, end)
                bins.append(_Bin(number, first, len(chunks)))
            sort[stable=True](bins, _Bin.before)
            if self._csi:
                offsets.reserve(len(bins))
                for b in bins:
                    # Never let an empty bin or an inconsistent lower
                    # offset hide records in the first chunk.
                    var loffset = by_number[b.number]
                    if b.first == b.limit or loffset > chunks[b.first].start:
                        loffset = 0
                    offsets.append(loffset)
            else:
                var windows = c.count(8)
                for _ in range(windows):
                    offsets.append(c.offset())
            self._refs.append(_Reference(bins^, chunks^, offsets^, metadata))
        if c.pos != len(data):
            self._unplaced = c.offset()
        if c.pos != len(data):
            raise Error("Trailing bytes in alignment index")

    # Factory methods
    @staticmethod
    def discover(path: String) raises -> Self:
        """Find an adjacent index, preferring .csi over .bai.

        Pass the data file path. For an explicit index path, use Index(path).
        An absent or unreadable index raises an error.

        ```mojo
        from blazeseq import Index

        var index = Index.discover("reads.bam")
        print(index.is_csi())
        ```
        """
        for suffix in [".csi", ".bai"]:
            var candidate = path + suffix
            if Path(candidate).exists():
                return Self(candidate)
        raise Error("Alignment index unavailable")

    @staticmethod
    def build[
        S: _IndexSource
    ](mut reader: S, *, format: IndexFormat = .auto) raises -> Self:
        """Scan a reader from its first alignment through EOF to build an index.

        The @HD line must declare SO:coordinate. To reuse a seekable reader,
        save `reader.tell()` before building and call `reader.seek(start)` with
        that saved offset after the scan.

        Call this before reading any rows. The scan advances the reader,
        including on forward-only BGZF input. To leave your current reader
        untouched, use the path overload.

        Parameters:
            S: Alignment source that reports BGZF virtual offsets.

        Args:
            reader: Coordinate-sorted input at the first alignment.
            format: Binning scheme. Automatic selection uses CSI when the
                declared references exceed BAI limits.

        Returns:
            An independent index in memory.

        Raises:
            Error: The reader has advanced, a record cannot be read or the
                input cannot be represented in the requested index.
        """
        var start = reader.tell()
        if start != reader._first_offset():
            raise Error(
                "Index construction must start at the first alignment. "
                "Reopen the input or use Index.build(path)."
            )
        var builder = IndexBuilder(reader.header(), format=format)
        while case .some(row) = reader.next_view():
            var end = reader.tell()
            builder.add(row, start, end)
            start = end
        return builder^.finish()

    @staticmethod
    def build(path: String, *, format: IndexFormat = .auto) raises -> Self:
        """Build an in-memory index without moving an existing reader.

        The @HD line must declare SO:coordinate even if the rows are sorted.

        The input must be BGZF-compressed and coordinate sorted. The reader
        detects BAM by its decompressed signature. SAM input needs a reference
        dictionary for resolving named references.

        Args:
            path: Alignment file to scan, distinct from the output index.
            format: Select BAI or CSI explicitly or let the dictionary decide.

        Returns:
            An index ready to query or write to a sidecar.

        Raises:
            Error: The input cannot be opened, decoded or indexed.

        ```mojo
        from blazeseq import Index, IndexFormat

        var index = Index.build("reads.bam", format=IndexFormat.csi)
        index.write("reads.bam.csi")
        ```
        """
        from blazeseq.bam.reader import BamReader
        from blazeseq.sam.reader import SamReader

        var source = BgzfReader(FileReader(Path(path)))
        # The four-byte signature can span more than one BGZF member.
        var magic = Array[Byte, 4](fill=0)
        var size = 0
        while size < 4:
            var n = Int(read_into_span(source, Span(magic), 4 - size, size))
            if not n:
                break
            size += n
        source.seek(VirtualOffset(0))
        if size == 4 and _le32(Span(magic), 0) == 0x014D4142:
            var bam = BamReader(decoded=source^)
            return Self.build(bam, format=format)
        var sam = SamReader(source^, require_dictionary=True)
        return Self.build(sam, format=format)

    # Trait implementations
    def __len__(self) -> Int:
        """Return the number of indexed reference sequences."""
        return len(self._refs)

    # Public methods
    def write(self, path: String) raises:
        """Write a raw BAI or BGZF-compressed CSI in the resolved format."""
        from .binary import put, size32
        from blazeseq.io.bgzf_writer import BgzfEncoder
        from blazeseq.io.writers import FileWriter, _complete

        var data = List[Byte]()
        if self._csi:
            put[4](data, 0x01495343)
            put[4](data, self._shift)
            put[4](data, self._depth)
            put[4](data, 0)
        else:
            put[4](data, 0x01494142)
        size32(data, len(self._refs))
        for ref_idx in range(len(self._refs)):
            ref entry = self._refs[ref_idx]
            size32(data, len(entry.bins) + Int(Bool(entry.metadata)))
            for i in range(len(entry.bins)):
                var b = entry.bins[i]
                put[4](data, b.number)
                if self._csi:
                    # Zero is a conservative lower bound for newly built bins.
                    put[8](
                        data, Int(entry.offsets[i]) if len(entry.offsets) else 0
                    )
                size32(data, b.limit - b.first)
                for j in range(b.first, b.limit):
                    put[8](data, Int(entry.chunks[j].start))
                    put[8](data, Int(entry.chunks[j].end))
            if case .some(meta) = entry.metadata:
                put[4](data, ((1 << (3 * (self._depth + 1))) - 1) // 7 + 1)
                if self._csi:
                    put[8](data, 0)
                put[4](data, 2)
                put[8](data, Int(meta.start.packed))
                put[8](data, Int(meta.end.packed))
                put[8](data, Int(meta.mapped))
                put[8](data, Int(meta.unmapped))
            if not self._csi:
                size32(data, len(entry.offsets))
                for offset in entry.offsets:
                    put[8](data, Int(offset))
        if case .some(count) = self._unplaced:
            put[8](data, Int(count))
        var sent = 0
        if self._csi:
            var dst = BgzfEncoder(FileWriter(path))
            _complete(dst, Span(data), sent)
            dst.close()
        else:
            var dst = FileWriter(path)
            _complete(dst, Span(data), sent)
            dst.close()

    def format(self) -> IndexFormat:
        """Return the resolved format, always .bai or .csi."""
        return IndexFormat.csi if self._csi else IndexFormat.bai

    def is_csi(self) -> Bool:
        """Return true for CSI and false for BAI."""
        return self._csi

    def metadata(self, reference_id: Int) raises -> Optional[IndexMetadata]:
        """Return None if the reference lacks a pseudo-bin. Invalid IDs raise.
        """
        if reference_id < 0 or reference_id >= len(self):
            raise Error("Invalid alignment index reference ID")
        return self._refs[reference_id].metadata

    def unplaced_count(self) -> Optional[UInt64]:
        """Return the optional count of records without coordinates."""
        return self._unplaced

    def plan(
        self, header: AlignmentHeader, region: Region
    ) raises -> AlignmentQueryPlan:
        """Resolve a single region against the indexed file’s header. The plan
        retains neither header nor index and can be executed repeatedly on that
        file.
        """
        return self._plan_one(
            header, region.name.as_string_slice(), region.bounds
        )

    def plan(
        self, header: AlignmentHeader, regions: List[Region]
    ) raises -> AlignmentQueryPlan:
        """Resolve multiple regions once for repeated queries of the same file.

        For a single traversal use `reader.query_many()`. A saved plan avoids
        repeating name resolution and interval merging. It does not contain
        the matching records. Each `execute()` reads the file again.

        Args:
            header: Reference dictionary from the indexed file.
            regions: Named, zero-based half-open intervals. Overlapping
                intervals contribute their union.

        Returns:
            An independent plan. Each query visits matching rows once in
            file order and borrows the plan until the cursor is finished.

        Raises:
            Error: An unknown reference, incompatible header or invalid
                index prevents planning.

        ```mojo
        from blazeseq import BamReader, Index, Region

        var reader = BamReader("reads.bam")
        var index = Index.discover("reads.bam")
        var regions: List[Region] = [
            Region("chr1", 0, 100), Region("chr1", 90, 150)
        ]
        var plan = index.plan(reader.header(), regions)
        var hits = reader.execute(plan)
        while case .some(row) = hits.next_view():
            print(row.qname())
        ```
        """
        self._check(header)
        var windows = List[_ResolvedRegion](capacity=len(regions))
        var id = -1
        for i in range(len(regions)):
            ref region = regions[i]
            if i == 0 or region.name != regions[i - 1].name:
                id = Self._resolve(header, region.name.as_string_slice())
            if not region.bounds.is_empty():
                windows.append(self._window(id, region.bounds))
        _merge(windows)
        return self._plan(header._sam, windows^)

    def plan_unmapped(
        self, *, include_placed: Bool = False
    ) -> AlignmentQueryPlan:
        """Select the unplaced tail by default. Set `include_placed=True` to
        include flag-unmapped rows with coordinates as well.
        """
        var chunks = List[_PlannedChunk]()
        chunks.append(
            _PlannedChunk(
                UInt64(0) if include_placed else self._last, ~UInt64(0), Int.max
            )
        )
        var mode: _QueryMode = .unmapped if include_placed else .unplaced
        return AlignmentQueryPlan(
            List[_ResolvedRegion](), chunks^, len(self), mode, self._sam
        )

    # Private helpers
    def _check(self, header: AlignmentHeader) raises:
        if self._sam.or_else(header._sam) != header._sam:
            raise Error("Alignment index format mismatch")
        if len(self) != header.reference_count():
            raise Error("Alignment index reference count mismatch")

    @staticmethod
    def _resolve(header: AlignmentHeader, name: StringSpan) raises -> Int:
        guard case .some(id) = header.reference_id(name) else:
            raise Error("Unknown reference or invalid alignment interval")
        return id

    def _window(self, id: Int, bounds: Interval) raises -> _ResolvedRegion:
        if bounds.end() > UInt64(1 << (self._shift + 3 * self._depth)):
            raise Error("Interval outside alignment index coordinate range")
        return _ResolvedRegion(id, Int(bounds.start()), Int(bounds.end()))

    def _plan_one(
        self, header: AlignmentHeader, name: StringSpan, bounds: Interval
    ) raises -> AlignmentQueryPlan:
        self._check(header)
        var id = Self._resolve(header, name)
        var windows = List[_ResolvedRegion]()
        if not bounds.is_empty():
            windows.append(self._window(id, bounds))
        return self._plan(header._sam, windows^)

    def _plan(
        self, sam: Bool, var windows: List[_ResolvedRegion]
    ) raises -> AlignmentQueryPlan:
        var chunks = List[_PlannedChunk]()
        var leaf_base = ((1 << (3 * self._depth)) - 1) // 7
        for i in range(len(windows)):
            var w = windows[i]
            var left = w.start >> self._shift
            var right = (w.end - 1) >> self._shift
            # Identical leaf spans have identical bins and file bounds.
            # Select them once, retaining the final window for pruning.
            if i + 1 < len(windows):
                var nxt = windows[i + 1]
                if (
                    w.id == nxt.id
                    and left == nxt.start >> self._shift
                    and right == (nxt.end - 1) >> self._shift
                ):
                    continue
            ref entry = self._refs[w.id]
            var lower = UInt64(0)
            if self._csi:
                lower = entry.csi_lower(leaf_base + left)
            elif left < len(entry.offsets):
                lower = entry.offsets[left]
            var upper = entry.upper(leaf_base + right)
            if lower >= upper:
                continue
            var bounds = _PlannedChunk(lower, upper, i)
            for level in range(self._depth + 1):
                var shift = 3 * (self._depth - level)
                var base = ((1 << (3 * level)) - 1) // 7
                entry.select(
                    base + (left >> shift),
                    base + (right >> shift),
                    bounds,
                    chunks,
                )
        _merge(chunks)
        return AlignmentQueryPlan(windows^, chunks^, len(self), .regions, sam)


struct IndexBuilder(Movable):
    """Incrementally index a complete, coordinate-sorted alignment stream.

    Save `start = reader.tell()` before the first row and `end = reader.tell()`
    after reading it. Pass both offsets to `add()` and use that end as the
    next start. After the last row, `builder^.finish()` returns an in-memory
    index. Call `index.write(path)` separately to save a sidecar.
    """

    # Fields
    var _index: Index
    var _pending: Dict[Int, List[_Chunk]]
    var _previous_id: Int
    var _previous_pos: Int
    var _next: Optional[UInt64]
    var _failed: Bool

    # Lifecycle methods
    def __init__(
        out self, header: AlignmentHeader, *, format: IndexFormat = .auto
    ) raises:
        """Require @HD SO:coordinate and select the index format from the
        dictionary before adding any rows.
        """
        var sorted = False
        if case .some(info) = header.info():
            if case .some(order) = info.get("SO"):
                sorted = order == "coordinate"
        if not sorted:
            raise Error(
                "Alignment indexing requires @HD SO:coordinate. "
                "Coordinate-sort the input and retain its sort declaration."
            )
        var longest = 0
        for n in header.lengths:
            longest = max(longest, n)
        if format == IndexFormat.bai and longest > 1 << 29:
            raise Error("Reference exceeds the BAI limit of 2^29 bases")
        var csi = format == IndexFormat.csi or longest > 1 << 29
        var depth = 5
        if csi:
            depth = 0
            while longest > 1 << (14 + 3 * depth):
                depth += 1
        self._index = Index(_csi=csi)
        self._index._depth = depth
        self._index._sam = header._sam
        self._index._refs.reserve(header.reference_count())
        self._pending = Dict[Int, List[_Chunk]]()
        self._previous_id = -1
        self._previous_pos = -1
        self._index._unplaced = UInt64(0)
        for _ in range(header.reference_count()):
            self._index._refs.append(
                _Reference(List[_Bin](), List[_Chunk](), List[UInt64](), None)
            )
        self._next = None
        self._failed = False

    # Public methods
    def add[
        A: Alignment
    ](mut self, ref row: A, start: VirtualOffset, end: VirtualOffset) raises:
        """Add one row with its start and exclusive end. The next start must equal
        this end. After a rejected range or out-of-order row, restart with a
        fresh builder.
        """
        if self._failed:
            raise Error("Alignment index builder failed")
        self._failed = True
        if (
            start.packed >= end.packed
            or self._next.or_else(start.packed) != start.packed
        ):
            raise Error("Invalid or discontinuous alignment virtual offsets")
        var id = row.reference_id().or_else(-1)
        if self._index._sam.value():
            # Headerless sequential SAM can have a name without a dictionary ID.
            if id < 0 and String(row.reference_name()).byte_length():
                raise Error("Unknown SAM reference")
            if (
                not row.mate_reference_id()
                and String(row.mate_reference_name()).byte_length()
            ):
                raise Error("Unknown SAM mate reference")
        if id >= len(self._index._refs):
            raise Error("Invalid alignment index reference ID")
        self._add_interval(
            id,
            row.start().or_else(-1),
            row.overlap_end().or_else(-1),
            row.flags().is_unmapped(),
            start,
            end,
        )
        self._next = end.packed
        self._failed = False

    def finish(deinit self) raises -> Index:
        """Consume the builder after the caller has reached clean EOF."""
        if self._failed:
            raise Error("Alignment index builder failed")
        self._flush()
        return self._index^

    # Private helpers
    def _flush(mut self) raises:
        if self._previous_id < 0:
            return
        ref entry = self._index._refs[self._previous_id]
        for number in self._pending:
            var first = len(entry.chunks)
            entry.chunks.extend(Span(self._pending[number]))
            entry.bins.append(_Bin(number, first, len(entry.chunks)))
        sort[stable=True](entry.bins, _Bin.before)
        self._pending.clear()

    def _add_interval(
        mut self,
        id: Int,
        start: Int,
        end: Int,
        unmapped: Bool,
        begin: VirtualOffset,
        limit: VirtualOffset,
    ) raises:
        if id < 0 and start < 0 and unmapped:
            self._index._unplaced.value() += 1
            return
        if id < 0 or start < 0:
            raise Error("Incomplete alignment coordinates")
        if self._index._unplaced.value():
            raise Error("Positioned row after unplaced tail")
        if id < self._previous_id or (
            id == self._previous_id and start < self._previous_pos
        ):
            raise Error("Alignment records out of coordinate order")
        if end > 1 << (self._index._shift + 3 * self._index._depth):
            raise Error("Alignment outside index coordinate range")
        if id != self._previous_id:
            self._flush()
            self._previous_id = id
        self._previous_pos = start
        ref entry = self._index._refs[id]
        var meta = entry.metadata.or_else(IndexMetadata(begin, limit, 0, 0))
        meta.end = limit
        if unmapped:
            meta.unmapped += 1
        else:
            meta.mapped += 1
        entry.metadata = meta
        self._index._last = limit.packed

        # Select the smallest bin containing [start, end).
        var level = self._index._depth
        var shift = self._index._shift
        while level and start >> shift != (end - 1) >> shift:
            level -= 1
            shift += 3
        var number = ((1 << (3 * level)) - 1) // 7 + (start >> shift)
        ref runs = self._pending.setdefault(number, List[_Chunk]())
        if len(runs) and runs[len(runs) - 1].end == begin.packed:
            runs[len(runs) - 1].end = limit.packed
        else:
            runs.append(_Chunk(begin.packed, limit.packed))

        # In sorted input the first row reaching a window supplies its
        # lower bound. Gaps can safely point at the next positioned row.
        if not self._index._csi:
            var last = (end - 1) >> self._index._shift
            while len(entry.offsets) <= last:
                entry.offsets.append(begin.packed)


@fieldwise_init
struct _Cursor[o: ImmOrigin](Movable):
    var data: Span[Byte, Self.o]
    var pos: Int

    def check(self, n: Int) raises:
        if n > len(self.data) - self.pos:
            raise Error("Truncated alignment index")

    def word(mut self) raises -> Int:
        self.check(4)
        self.pos += 4
        return _le32(self.data, self.pos - 4)

    def count(mut self, width: Int) raises -> Int:
        var n = self.word()
        if n > 2147483647:
            raise Error("Negative alignment index count")
        self.check(n * width)
        return n

    def offset(mut self) raises -> UInt64:
        var lo = UInt64(self.word())
        return lo | (UInt64(self.word()) << 32)


def _read_index(path: String, limit: Int) raises -> List[Byte]:
    var f = FileReader(Path(path))
    var size = f.handle.seek(0, 2)
    if limit < 8 or size > UInt64(limit):
        raise Error("Alignment index exceeds size limit")
    _ = f.handle.seek(0)
    var magic = f.read_bytes(2)
    _ = f.handle.seek(0)
    if len(magic) != 2 or magic[0] != 31 or magic[1] != 139:
        return f.read_bytes()
    var r = BgzfReader(f^)
    var result = List[Byte]()
    var buf = List[Byte](length=65536, fill=0)
    while True:
        var n = Int(read_into_span(r, Span(buf), len(buf)))
        if not n:
            break
        if n > limit - len(result):
            raise Error("Alignment index exceeds size limit")
        result.extend(Span(buf)[:n])
    return result^
