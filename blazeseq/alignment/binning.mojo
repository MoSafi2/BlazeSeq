"""Internal BGZF binning independent of alignment record encoding."""

from blazeseq.io import VirtualOffset
from .query import _Chunk, _PlannedChunk, _Ordered, _sort


@fieldwise_init
struct _Bin(_Ordered):
    var number: Int
    var first: Int
    var limit: Int

    def before(self, other: Self) -> Bool:
        return self.number <= other.number


@fieldwise_init
struct IndexMetadata(ImplicitlyCopyable):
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
    # BAI uses linear windows. CSI uses one loffset per sorted bin.
    var offsets: List[UInt64]
    var metadata: Optional[IndexMetadata]

    def _find(self, number: Int) -> Int:
        """First populated bin at or after number, or len(bins)."""
        var lo = 0
        var hi = len(self.bins)
        while lo < hi:
            var mid = (lo + hi) // 2
            if self.bins[mid].number < number:
                lo = mid + 1
            else:
                hi = mid
        return lo

    def csi_lower(self, leaf: Int) -> UInt64:
        # In-memory CSI indexes have no sidecar offsets.
        if not len(self.offsets):
            return 0
        var number = leaf
        while True:
            var i = self._find(number)
            if i < len(self.bins) and self.bins[i].number == number:
                return self.offsets[i]
            if number == 0:
                return 0
            # Search earlier siblings, then ascend from the first child.
            number = (number - 1) >> 3 if number % 8 == 1 else number - 1

    def upper(self, last_leaf: Int) -> UInt64:
        # Only bins wholly to the right can bound the end of a scan.
        # The first child shares its left boundary with its parent.
        var number = last_leaf + 1
        while True:
            while number % 8 == 1:
                number = (number - 1) >> 3
            if number == 0:
                return ~UInt64(0)
            var i = self._find(number)
            if i < len(self.bins):
                var b = self.bins[i]
                if b.number == number and b.first < b.limit:
                    return self.chunks[b.first].start
            number += 1

    def select(
        self,
        first: Int,
        last: Int,
        bounds: _PlannedChunk,
        mut chunks: List[_PlannedChunk],
    ):
        var i = self._find(first)
        while i < len(self.bins) and self.bins[i].number <= last:
            var b = self.bins[i]
            for j in range(b.first, b.limit):
                var chunk = self.chunks[j]
                var start = max(chunk.start, bounds.start)
                var end = min(chunk.end, bounds.end)
                if start < end:
                    chunks.append(_PlannedChunk(start, end, bounds.last_window))
            i += 1


struct _BinningIndexBuilder(Movable):
    """Accumulate one coordinate-sorted reference at a time."""

    var refs: List[_Reference]
    var depth: Int
    var shift: Int
    var csi: Bool
    var last: UInt64
    var pending: Dict[Int, List[_Chunk]]
    var previous_id: Int
    var previous_pos: Int
    var unplaced: UInt64

    def __init__(out self, shift: Int, depth: Int, csi: Bool):
        self.refs = List[_Reference]()
        self.depth = depth
        self.shift = shift
        self.csi = csi
        self.last = 0
        self.pending = Dict[Int, List[_Chunk]]()
        self.previous_id = -1
        self.previous_pos = -1
        self.unplaced = 0

    def _flush(mut self) raises:
        if self.previous_id < 0:
            return
        ref entry = self.refs[self.previous_id]
        for number in self.pending:
            var first = len(entry.chunks)
            entry.chunks.extend(Span(self.pending[number]))
            entry.bins.append(_Bin(number, first, len(entry.chunks)))
        _sort(entry.bins)
        self.pending.clear()

    def _fill_through(mut self, id: Int):
        while len(self.refs) <= id:
            self.refs.append(
                _Reference(List[_Bin](), List[_Chunk](), List[UInt64](), None)
            )

    def add(
        mut self,
        id: Int,
        start: Int,
        end: Int,
        unmapped: Bool,
        begin: VirtualOffset,
        limit: VirtualOffset,
    ) raises:
        if id < 0 and start < 0 and unmapped:
            self.unplaced += 1
            return
        if id < 0 or start < 0:
            raise Error("Incomplete alignment coordinates")
        if self.unplaced:
            raise Error("Positioned row after unplaced tail")
        if id < self.previous_id or (
            id == self.previous_id and start < self.previous_pos
        ):
            raise Error("Alignment records out of coordinate order")
        if end > 1 << (self.shift + 3 * self.depth):
            raise Error("Alignment outside index coordinate range")
        if id != self.previous_id:
            self._flush()
            self._fill_through(id)
            self.previous_id = id
        self.previous_pos = start
        ref entry = self.refs[id]
        var meta = entry.metadata.or_else(IndexMetadata(begin, limit, 0, 0))
        meta.end = limit
        if unmapped:
            meta.unmapped += 1
        else:
            meta.mapped += 1
        entry.metadata = meta
        self.last = limit.packed

        # Select the smallest bin containing [start, end).
        var level = self.depth
        var shift = self.shift
        while level and start >> shift != (end - 1) >> shift:
            level -= 1
            shift += 3
        var number = ((1 << (3 * level)) - 1) // 7 + (start >> shift)
        ref runs = self.pending.setdefault(number, List[_Chunk]())
        if len(runs) and runs[len(runs) - 1].end == begin.packed:
            runs[len(runs) - 1].end = limit.packed
        else:
            runs.append(_Chunk(begin.packed, limit.packed))

        # In sorted input the first row reaching a window supplies its
        # lower bound. Gaps can safely point at the next positioned row.
        if not self.csi:
            var last = (end - 1) >> self.shift
            while len(entry.offsets) <= last:
                entry.offsets.append(begin.packed)

    def finish(deinit self, count: Int) raises -> List[_Reference]:
        self._flush()
        self._fill_through(count - 1)
        return self.refs^
