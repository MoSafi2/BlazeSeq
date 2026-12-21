"""Native BAI and CSI indexes and zero-based, half-open BAM intervals."""

from std.collections import Set
from std.pathlib import Path
from blazeseq.io import BgzfReader, FileReader, VirtualOffset, read_into_span
from blazeseq.alignment.fields import _le32


@fieldwise_init
struct BamRegion(Copyable, Movable):
    """A zero-based half-open interval on a named reference."""

    var name: String
    """Reference dictionary name."""
    var start: Int
    """Inclusive start."""
    var end: Int
    """Exclusive end."""


@fieldwise_init
struct _Interval(ImplicitlyCopyable):
    var id: Int
    var start: Int
    var end: Int


@fieldwise_init
struct _Chunk(ImplicitlyCopyable):
    var start: UInt64
    var end: UInt64


@fieldwise_init
struct _Bin(ImplicitlyCopyable):
    var number: Int
    var first: Int
    var limit: Int


@fieldwise_init
struct BamIndexMetadata(ImplicitlyCopyable):
    """Optional per-reference statistics stored in a BAI or CSI pseudo-bin."""

    var start: VirtualOffset
    """First record on this reference."""
    var end: VirtualOffset
    """Exclusive end of the last record on this reference."""
    var mapped: UInt64
    """Mapped record count."""
    var unmapped: UInt64
    """Unmapped records assigned to this reference, excluding the unplaced tail."""


@fieldwise_init
struct _Reference(Movable):
    var bins: List[_Bin]
    var chunks: List[_Chunk]
    var linear: List[UInt64]
    var metadata: Optional[BamIndexMetadata]


@fieldwise_init
struct _Cursor[o: ImmOrigin](Movable):
    var data: Span[Byte, Self.o]
    var pos: Int

    def check(self, n: Int) raises:
        if n > len(self.data) - self.pos:
            raise Error("Truncated BAM index")

    def word(mut self) raises -> Int:
        self.check(4)
        self.pos += 4
        return _le32(self.data, self.pos - 4)

    def count(mut self, width: Int) raises -> Int:
        var n = self.word()
        if n > 2147483647:
            raise Error("Negative BAM index count")
        self.check(n * width)
        return n

    def offset(mut self) raises -> UInt64:
        var lo = UInt64(self.word())
        return lo | (UInt64(self.word()) << 32)


def _read_index(path: String, limit: Int) raises -> List[Byte]:
    var f = FileReader(Path(path))
    var size = f.handle.seek(0, 2)
    if limit < 8 or size > UInt64(limit):
        raise Error("BAM index exceeds size limit")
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
            raise Error("BAM index exceeds size limit")
        result.extend(Span(buf)[:n])
    return result^


struct BamIndex(Movable, Sized):
    """A BAI or CSI index in BAM dictionary order."""

    var _refs: List[_Reference]
    var _shift: Int
    var _depth: Int
    var _last: UInt64
    var _csi: Bool
    var _unplaced: Optional[UInt64]

    def __init__(
        out self, path: String, *, max_bytes: Int = 512 * 1024 * 1024
    ) raises:
        """Load a raw or BGZF-wrapped index with bounded decoded size."""
        var data = _read_index(path, max_bytes)
        self = Self(Span(data))

    def __init__(out self, data: Span[Byte, _]) raises:
        """Parse uncompressed BAI or CSI bytes without retaining the source."""
        var c = _Cursor(data, 0)
        var magic = c.word()
        self._csi = magic == 0x01495343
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
            var metadata = Optional[BamIndexMetadata](None)
            var seen = Set[Int]()
            var n = c.count(16 if self._csi else 8)
            for _ in range(n):
                var number = c.word()
                if number in seen:
                    raise Error("Duplicate BAM index bin")
                seen.add(number)
                if self._csi:
                    _ = (
                        c.offset()
                    )  # Optional lower bound. Keep all candidate chunks.
                var m = c.count(16)
                if number == bin_count + 1:
                    if m != 2:
                        raise Error("Invalid BAM index metadata")
                    var begin = VirtualOffset(c.offset())
                    var limit = VirtualOffset(c.offset())
                    if limit.packed < begin.packed:
                        raise Error("Reversed BAM index metadata range")
                    var mapped = c.offset()
                    var unmapped = c.offset()
                    metadata = BamIndexMetadata(begin, limit, mapped, unmapped)
                    continue
                if number >= bin_count:
                    raise Error("Invalid BAM index bin")
                var first = len(chunks)
                for _ in range(m):
                    var start = c.offset()
                    var end = c.offset()
                    if end <= start:
                        raise Error("Invalid BAM index chunk")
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
            raise Error("Trailing bytes in BAM index")

    def __len__(self) -> Int:
        """Return the number of indexed reference sequences."""
        return len(self._refs)

    def is_csi(self) -> Bool:
        """Return true for CSI and false for BAI."""
        return self._csi

    def metadata(self, reference_id: Int) raises -> Optional[BamIndexMetadata]:
        """Return None if the reference lacks a pseudo-bin. Invalid IDs raise.
        """
        if reference_id < 0 or reference_id >= len(self):
            raise Error("Invalid BAM index reference ID")
        return self._refs[reference_id].metadata

    def unplaced_count(self) -> Optional[UInt64]:
        """Return the optional count of records without coordinates."""
        return self._unplaced

    def _select(self, region: _Interval, mut out_chunks: List[_Chunk]) raises:
        if region.end > 1 << (self._shift + 3 * self._depth):
            raise Error("Interval outside BAM index coordinate range")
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


def _merge(mut chunks: List[_Chunk]):
    # Bottom-up merge sort by file offset, then union overlapping ranges.
    # Bins can arrive in arbitrary order, including across references.
    var n = len(chunks)
    if n < 2:
        return
    var temp = List[_Chunk](length=n, fill=_Chunk(0, 0))
    var width = 1
    while width < n:
        for start in range(0, n, width * 2):
            var mid = min(start + width, n)
            var end = min(mid + width, n)
            var a = start
            var b = mid
            for k in range(start, end):
                if a < mid and (b == end or chunks[a].start <= chunks[b].start):
                    temp[k] = chunks[a]
                    a += 1
                else:
                    temp[k] = chunks[b]
                    b += 1
        chunks, temp = temp^, chunks^
        width *= 2
    var j = 0
    for i in range(1, n):
        var chunk = chunks[i]
        if chunk.start <= chunks[j].end:
            chunks[j].end = max(chunks[j].end, chunk.end)
        else:
            j += 1
            chunks[j] = chunk
    while len(chunks) > j + 1:
        _ = chunks.pop()
