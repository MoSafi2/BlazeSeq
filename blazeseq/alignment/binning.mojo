"""Internal BGZF binning independent of alignment record encoding."""

from blazeseq.io import VirtualOffset

from .query import _Chunk, _Ordered, _PlannedChunk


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
struct _Bin(_Ordered):
    var number: Int
    var first: Int
    var limit: Int

    def before(self, other: Self) -> Bool:
        return self.number <= other.number


@fieldwise_init
struct _Reference(Movable):
    var bins: List[_Bin]
    var chunks: List[_Chunk]
    # BAI uses linear windows. CSI uses one loffset per sorted bin.
    var offsets: List[UInt64]
    var metadata: Optional[IndexMetadata]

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
