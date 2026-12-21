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
    _BinningIndexBuilder,
    AlignmentIndexMetadata,
)
from blazeseq.alignment.query import (
    AlignmentQueryPlan,
    _Interval,
    _QueryMode,
    _Chunk,
    _merge,
)


@fieldwise_init
struct AlignmentRegion(Copyable, Movable):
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


struct _Index[sam: Bool](Movable, Sized):
    """An independent index in reference dictionary order."""

    var _refs: List[_Reference]
    var _shift: Int
    var _depth: Int
    var _last: UInt64
    var _csi: Bool
    var _unplaced: Optional[UInt64]

    def __init__(
        out self, *, var _built: _BinningIndexBuilder, _count: Int
    ) raises:
        self._shift = _built.shift
        self._depth = _built.depth
        self._last = _built.last
        self._csi = _built.csi
        self._unplaced = _built.unplaced
        self._refs = _built^.finish(_count)

    @staticmethod
    def discover(path: String) raises -> Self:
        """Open the .csi sidecar, falling back to .bai only for BAM."""
        if Path(path + ".csi").exists():
            return Self(path + ".csi")
        comptime if not Self.sam:
            if Path(path + ".bai").exists():
                return Self(path + ".bai")
        raise Error("Alignment index unavailable")

    @staticmethod
    def build(path: String) raises -> Self:
        """Build an independent in-memory index with a single forward scan."""
        from blazeseq.bam.reader import BamReader
        from blazeseq.sam.reader import SamReader

        comptime if Self.sam:
            var reader = SamReader.open_bgzf(path, require_dictionary=True)
            return _scan(reader, _IndexBuilder[Self.sam](reader.header()))
        else:
            var reader = BamReader(path)
            return _scan(reader, _IndexBuilder[Self.sam](reader.header()))

    def __init__(
        out self, path: String, *, max_bytes: Int = 512 * 1024 * 1024
    ) raises:
        """Load a raw or BGZF-wrapped index with bounded decoded size."""
        var data = _read_index(path, max_bytes)
        self = Self(Span(data))

    def __init__(out self, data: Span[Byte, _]) raises:
        """Parse raw CSI (or BAI for BAM) without retaining the source."""
        var c = _Cursor(data, 0)
        var magic = c.word()
        self._csi = magic == 0x01495343
        comptime if Self.sam:
            if not self._csi:
                raise Error("Expected CSI index for BGZF SAM")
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
            var metadata = Optional[AlignmentIndexMetadata](None)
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
                    metadata = AlignmentIndexMetadata(
                        begin, limit, mapped, unmapped
                    )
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

    def is_csi(self) -> Bool:
        """Return true for CSI and false for BAI."""
        return self._csi

    def metadata(
        self, reference_id: Int
    ) raises -> Optional[AlignmentIndexMetadata]:
        """Return None if the reference lacks a pseudo-bin. Invalid IDs raise.
        """
        if reference_id < 0 or reference_id >= len(self):
            raise Error("Invalid alignment index reference ID")
        return self._refs[reference_id].metadata

    def unplaced_count(self) -> Optional[UInt64]:
        """Return the optional count of records without coordinates."""
        return self._unplaced

    def _check(self, header: AlignmentHeader) raises:
        if len(self) != len(header.names):
            raise Error("Alignment index reference count mismatch")

    def plan(
        self, header: AlignmentHeader, region: AlignmentRegion
    ) raises -> AlignmentQueryPlan:
        """Resolve a single region without retaining the header or index."""
        var regions = List[AlignmentRegion]()
        regions.append(region.copy())
        return self.plan(header, regions)

    def plan(
        self, header: AlignmentHeader, regions: List[AlignmentRegion]
    ) raises -> AlignmentQueryPlan:
        """Plan the union of half-open intervals in file order."""
        self._check(header)
        var windows = List[_Interval]()
        for region in regions:
            var id = header.reference_id(region.name).or_else(-1)
            if id < 0 or region.start < 0 or region.end < region.start:
                raise Error("Unknown reference or invalid alignment interval")
            if region.end > region.start:
                windows.append(_Interval(id, region.start, region.end))
        _merge(windows)
        var chunks = List[_Chunk]()
        for window in windows:
            self._select(window, chunks)
        _merge(chunks)
        return AlignmentQueryPlan(
            windows^, chunks^, len(self), .regions, Self.sam
        )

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
            List[_Interval](), chunks^, len(self), mode, Self.sam
        )

    def _select(self, region: _Interval, mut out_chunks: List[_Chunk]) raises:
        if region.end > 1 << (self._shift + 3 * self._depth):
            raise Error("Interval outside alignment index coordinate range")
        ref entry = self._refs[region.id]
        var lower = UInt64(0)
        var window = region.start >> self._shift
        if window < len(entry.linear):
            lower = entry.linear[window]
        for b in entry.bins:
            # At each level eight child bins cover one parent. Select the
            # unique level for this bin and compare its ordinal to the query.
            var level = self._depth
            while level and b.number < ((1 << (3 * level)) - 1) // 7:
                level -= 1
            var ordinal = b.number - ((1 << (3 * level)) - 1) // 7
            var shift = self._shift + 3 * (self._depth - level)
            if (
                ordinal < region.start >> shift
                or ordinal > (region.end - 1) >> shift
            ):
                continue
            for i in range(b.first, b.limit):
                var chunk = entry.chunks[i]
                if chunk.end > lower:
                    out_chunks.append(
                        _Chunk(max(lower, chunk.start), chunk.end)
                    )


struct _IndexBuilder[sam: Bool](Movable):
    """Incrementally index a complete, coordinate-sorted alignment stream."""

    var _bins: _BinningIndexBuilder
    var _count: Int
    var _next: Optional[UInt64]
    var _failed: Bool

    def __init__(out self, header: AlignmentHeader) raises:
        """Require SO:coordinate. Use CSI for SAM or long references."""
        var sorted = False
        for line in header.records():
            if line.kind() == "@HD":
                if case .some(order) = line.get("SO"):
                    sorted = order == "coordinate"
            break
        if not sorted:
            raise Error("Alignment indexing requires @HD SO:coordinate")
        var long_reference = False
        for n in header.lengths:
            if n > 1 << 29:
                long_reference = True
                break
        self._bins = _BinningIndexBuilder(
            14, 6 if long_reference else 5, Self.sam or long_reference
        )
        self._count = len(header.names)
        self._next = None
        self._failed = False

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
        comptime if Self.sam:
            # Headerless sequential SAM can have a name without a dictionary ID.
            if id < 0 and String(row.reference_name()).byte_length():
                raise Error("Unknown SAM reference")
        if id >= self._count:
            raise Error("Invalid alignment index reference ID")
        self._bins.add(
            id,
            row.position().or_else(-1),
            row.overlap_end().or_else(-1),
            row.flags().is_unmapped(),
            start,
            end,
        )
        self._next = end.packed
        self._failed = False

    def finish(deinit self) raises -> _Index[Self.sam]:
        """Consume the builder after the caller has reached clean EOF."""
        if self._failed:
            raise Error("Alignment index builder failed")
        return _Index[Self.sam](_built=self._bins^, _count=self._count)


def _scan[
    S: _IndexSource, sam: Bool
](mut reader: S, var builder: _IndexBuilder[sam]) raises -> _Index[sam]:
    var start = reader.tell()
    while case .some(row) = reader.next_view():
        var end = reader.tell()
        builder.add(row, start, end)
        start = end
    return builder^.finish()
