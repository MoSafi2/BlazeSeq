"""BAI and CSI construction, loading and planning for BGZF alignments."""

from std.collections import Set
from std.pathlib import Path
from blazeseq.io import BgzfReader, FileReader, VirtualOffset, read_into_span
from blazeseq.alignment.fields import _le32
from blazeseq.alignment.header import AlignmentHeader
from blazeseq.alignment.record import Alignment
from .reader import _IndexSource
from blazeseq.alignment.binning import (
    _Bin,
    _Reference,
    IndexMetadata,
)
from blazeseq.alignment.query import (
    AlignmentQueryPlan,
    _Interval,
    _QueryMode,
    _Chunk,
    _merge,
    _first_window,
)


enum IndexFormat(Equatable, TrivialRegisterPassable):
    """Select the binning scheme independently of the alignment encoding."""

    case auto
    """Use BAI if all declared references fit, otherwise CSI."""
    case bai
    """Require BAI with its fixed 2^29-base coordinate limit."""
    case csi
    """Build CSI with a 14-bit minimum shift and depth set by the dictionary."""


@fieldwise_init
struct Region(Copyable, Movable):
    """A zero-based half-open interval on a named reference."""

    var name: String
    """Reference dictionary name."""
    var start: Int
    """Inclusive start."""
    var end: Int
    """Exclusive end."""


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


struct Index(Movable, Sized):
    """An independent index in reference dictionary order."""

    var _refs: List[_Reference]
    var _shift: Int
    var _depth: Int
    var _last: UInt64
    var _csi: Bool
    var _sam: Optional[Bool]  # Sidecars do not encode the alignment format.
    var _unplaced: Optional[UInt64]

    def __init__(out self, *, var _built: IndexBuilder) raises:
        self._sam = _built._sam
        self._shift = _built._shift
        self._depth = _built._depth
        self._last = _built._last
        self._csi = _built._csi
        self._unplaced = _built._unplaced
        self._refs = List[_Reference]()
        swap(self._refs, _built._refs)

    @staticmethod
    def discover(path: String) raises -> Self:
        """Open the adjacent .csi or .bai sidecar, preferring CSI."""
        for suffix in [".csi", ".bai"]:
            var candidate = path + suffix
            if Path(candidate).exists():
                return Self(candidate)
        raise Error("Alignment index unavailable")

    @staticmethod
    def build[
        S: _IndexSource
    ](mut reader: S, *, format: IndexFormat = .auto) raises -> Self:
        """Scan from the first alignment to EOF, including forward-only BGZF."""
        var start = reader.tell()
        if start != reader._first_offset():
            raise Error("Index construction must start at the first alignment")
        var builder = IndexBuilder(reader.header(), format=format)
        while case .some(row) = reader.next_view():
            var end = reader.tell()
            builder.add(row, start, end)
            start = end
        return builder^.finish()

    @staticmethod
    def build(path: String, *, format: IndexFormat = .auto) raises -> Self:
        """Build independently from a BGZF path, detecting BAM by its magic."""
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

    def __init__(
        out self, path: String, *, max_bytes: Int = 512 * 1024 * 1024
    ) raises:
        """Load a raw or BGZF-wrapped index with bounded decoded size."""
        var data = _read_index(path, max_bytes)
        self = Self(Span(data))

    def __init__(out self, data: Span[Byte, _]) raises:
        """Parse raw CSI or BAI without retaining the source."""
        var c = _Cursor(data, 0)
        var magic = c.word()
        self._csi = magic == 0x01495343
        self._sam = None
        self._shift = 14
        self._depth = 5
        self._last = 0
        self._refs = List[_Reference]()
        self._unplaced = None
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
            var linear = List[UInt64]()
            var metadata = Optional[IndexMetadata](None)
            var seen = Set[Int]()
            var n = c.count(16 if self._csi else 8)
            for _ in range(n):
                var number = c.word()
                if number in seen:
                    raise Error("Duplicate alignment index bin")
                seen.add(number)
                if self._csi:
                    _ = (
                        c.offset()
                    )  # Optional lower bound. Keep all candidate chunks.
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
            if not self._csi:
                var windows = c.count(8)
                for _ in range(windows):
                    linear.append(c.offset())
            self._refs.append(_Reference(bins^, chunks^, linear^, metadata))
        if c.pos != len(data):
            self._unplaced = c.offset()
        if c.pos != len(data):
            raise Error("Trailing bytes in alignment index")

    def __len__(self) -> Int:
        """Return the number of indexed reference sequences."""
        return len(self._refs)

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

    def _check(self, header: AlignmentHeader) raises:
        if self._sam.or_else(header._sam) != header._sam:
            raise Error("Alignment index format mismatch")
        if len(self) != header.reference_count():
            raise Error("Alignment index reference count mismatch")

    def plan(
        self, header: AlignmentHeader, region: Region
    ) raises -> AlignmentQueryPlan:
        """Resolve a single region without retaining the header or index."""
        return self._plan_one(header, region.name, region.start, region.end)

    @staticmethod
    def _resolve(
        header: AlignmentHeader, name: StringSpan, start: Int, end: Int
    ) raises -> _Interval:
        var id = header.reference_id(name).or_else(-1)
        if id < 0 or start < 0 or end < start:
            raise Error("Unknown reference or invalid alignment interval")
        return _Interval(id, start, end)

    def _plan_one(
        self, header: AlignmentHeader, name: StringSpan, start: Int, end: Int
    ) raises -> AlignmentQueryPlan:
        self._check(header)
        var window = Self._resolve(header, name, start, end)
        var windows = List[_Interval]()
        if start < end:
            windows.append(window)
        return self._plan(header._sam, windows^)

    def plan(
        self, header: AlignmentHeader, regions: List[Region]
    ) raises -> AlignmentQueryPlan:
        """Plan the union of half-open intervals in file order."""
        self._check(header)
        var windows = List[_Interval]()
        for i in range(len(regions)):
            ref region = regions[i]
            var window = Self._resolve(
                header, region.name, region.start, region.end
            )
            if window.start < window.end:
                windows.append(window)
        _merge(windows)
        return self._plan(header._sam, windows^)

    def _plan(
        self, sam: Bool, var windows: List[_Interval]
    ) raises -> AlignmentQueryPlan:
        var chunks = List[_Chunk]()
        var i = 0
        while i < len(windows):
            var j = i + 1
            while j < len(windows) and windows[j].id == windows[i].id:
                j += 1
            self._select(Span(windows)[i:j], chunks)
            i = j
        _merge(chunks)
        return AlignmentQueryPlan(windows^, chunks^, len(self), .regions, sam)

    def plan_unmapped(
        self, *, include_placed: Bool = False
    ) -> AlignmentQueryPlan:
        """Plan the unplaced tail or all flag-unmapped records."""
        var chunks = List[_Chunk]()
        chunks.append(
            _Chunk(UInt64(0) if include_placed else self._last, ~UInt64(0))
        )
        var mode: _QueryMode = .unmapped if include_placed else .unplaced
        return AlignmentQueryPlan(
            List[_Interval](), chunks^, len(self), mode, self._sam
        )

    def _select(
        self, windows: Span[_Interval, _], mut out_chunks: List[_Chunk]
    ) raises:
        # Nonempty, disjoint, ordered windows on a single reference.
        if windows[len(windows) - 1].end > 1 << (self._shift + 3 * self._depth):
            raise Error("Interval outside alignment index coordinate range")
        var tid = windows[0].id
        ref entry = self._refs[tid]
        for b in entry.bins:
            # At each level eight child bins cover one parent. Select the
            # unique level for this bin and compare its ordinal to the query.
            var level = self._depth
            while level and b.number < ((1 << (3 * level)) - 1) // 7:
                level -= 1
            var ordinal = b.number - ((1 << (3 * level)) - 1) // 7
            var shift = self._shift + 3 * (self._depth - level)
            var start = ordinal << shift
            var end = (ordinal + 1) << shift
            var j = 0 if len(windows) == 1 else _first_window(
                windows, tid, start
            )
            if (
                j == len(windows)
                or windows[j].start >= end
                or windows[j].end <= start
            ):
                continue
            # The union of clipped chunks begins at the smallest applicable
            # linear bound. CSI and absent BAI entries contribute zero.
            var lower = UInt64(0)
            if len(entry.linear):
                lower = ~UInt64(0)
                while j < len(windows) and windows[j].start < end:
                    var k = windows[j].start >> self._shift
                    lower = min(lower, entry.linear[k]) if k < len(
                        entry.linear
                    ) else UInt64(0)
                    if not lower:
                        break
                    j += 1
            for i in range(b.first, b.limit):
                var chunk = entry.chunks[i]
                if chunk.end > lower:
                    out_chunks.append(
                        _Chunk(max(lower, chunk.start), chunk.end)
                    )


struct IndexBuilder(Movable):
    """Incrementally index a complete, coordinate-sorted alignment stream."""

    var _refs: List[_Reference]
    var _depth: Int
    var _shift: Int
    var _csi: Bool
    var _last: UInt64
    var _pending: Dict[Int, List[_Chunk]]
    var _previous_id: Int
    var _previous_pos: Int
    var _unplaced: UInt64

    var _count: Int
    var _sam: Bool
    var _next: Optional[UInt64]
    var _failed: Bool

    def __init__(
        out self, header: AlignmentHeader, *, format: IndexFormat = .auto
    ) raises:
        """Require SO:coordinate and resolve the requested scheme before scanning.
        """
        var sorted = False
        for line in header.records():
            if line.kind() == "@HD":
                if case .some(order) = line.get("SO"):
                    sorted = order == "coordinate"
            break
        if not sorted:
            raise Error("Alignment indexing requires @HD SO:coordinate")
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
        self._refs = List[_Reference]()
        self._depth = depth
        self._shift = 14
        self._csi = csi
        self._last = 0
        self._pending = Dict[Int, List[_Chunk]]()
        self._previous_id = -1
        self._previous_pos = -1
        self._unplaced = 0
        self._sam = header._sam
        self._count = header.reference_count()
        self._next = None
        self._failed = False

    def _flush(mut self) raises:
        if self._previous_id < 0:
            return
        ref entry = self._refs[self._previous_id]
        for number in self._pending:
            var first = len(entry.chunks)
            entry.chunks.extend(Span(self._pending[number]))
            entry.bins.append(_Bin(number, first, len(entry.chunks)))
        self._pending.clear()

    def _fill_through(mut self, id: Int):
        while len(self._refs) <= id:
            self._refs.append(
                _Reference(List[_Bin](), List[_Chunk](), List[UInt64](), None)
            )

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
            self._unplaced += 1
            return
        if id < 0 or start < 0:
            raise Error("Incomplete alignment coordinates")
        if self._unplaced:
            raise Error("Positioned row after unplaced tail")
        if id < self._previous_id or (
            id == self._previous_id and start < self._previous_pos
        ):
            raise Error("Alignment records out of coordinate order")
        if end > 1 << (self._shift + 3 * self._depth):
            raise Error("Alignment outside index coordinate range")
        if id != self._previous_id:
            self._flush()
            self._fill_through(id)
            self._previous_id = id
        self._previous_pos = start
        ref entry = self._refs[id]
        var meta = entry.metadata.or_else(IndexMetadata(begin, limit, 0, 0))
        meta.end = limit
        if unmapped:
            meta.unmapped += 1
        else:
            meta.mapped += 1
        entry.metadata = meta
        self._last = limit.packed

        # Select the smallest bin containing [start, end).
        var level = self._depth
        var shift = self._shift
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
        if not self._csi:
            var last = (end - 1) >> self._shift
            while len(entry.linear) <= last:
                entry.linear.append(begin.packed)

    def add[
        A: Alignment
    ](mut self, ref row: A, start: VirtualOffset, end: VirtualOffset) raises:
        """Add one record and its contiguous half-open virtual offset range."""
        if self._failed:
            raise Error("Alignment index builder failed")
        self._failed = True
        if (
            start.packed >= end.packed
            or self._next.or_else(start.packed) != start.packed
        ):
            raise Error("Invalid or discontinuous alignment virtual offsets")
        var id = row.reference_id().or_else(-1)
        if self._sam:
            # Headerless sequential SAM can have a name without a dictionary ID.
            if id < 0 and String(row.reference_name()).byte_length():
                raise Error("Unknown SAM reference")
            if (
                not row.mate_reference_id()
                and String(row.mate_reference_name()).byte_length()
            ):
                raise Error("Unknown SAM mate reference")
        if id >= self._count:
            raise Error("Invalid alignment index reference ID")
        self._add_interval(
            id,
            row.position().or_else(-1),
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
        self._fill_through(self._count - 1)
        return Index(_built=self^)
