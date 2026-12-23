"""Single-source coordinate-sorted pileup with borrowed columns."""

from .fields import BAM, CigarKind, CigarOp, _CigarStats, AlignmentCigar
from blazeseq.bam.decode import _cigar_stats
from .projection import _Coordinates, _Run
from .record import AlignmentRecord, _Slice
from .reader import _AlignmentReader


struct _Active[e: Int](Movable):
    # No self-references. Reuse both encoded storage and the logical CIGAR
    # when this slot becomes free, without unpacking bases or tags.
    var row: AlignmentRecord[Self.e]
    var ops: List[CigarOp]
    var cursor: _Coordinates
    var run: _Run
    var index: Int
    var end: Int
    var quality_length: Int

    def __init__(out self):
        self.row = AlignmentRecord[Self.e]()
        self.ops = List[CigarOp]()
        self.cursor = _Coordinates(0, 0)
        self.run = _Run(0, 0, CigarOp(0, CigarKind.MATCH))
        self.index = 0
        self.end = 0
        self.quality_length = 0

    def reset(
        mut self,
        mut incoming: AlignmentRecord[Self.e],
        start: Int,
        end: Int,
        cigar: _Slice,
        stats: _CigarStats,
    ) raises:
        swap(self.row, incoming)
        # The validated range is relative to the retained body, including CG.
        var data = cigar.get(Span(self.row._data))
        AlignmentCigar[type_of(data).origin, Self.e == BAM](
            data, stats
        ).decode_into(self.ops)
        # Validate once per active row, never once per pileup column.
        self.quality_length = len(self.row.quality().checked())
        self.cursor = _Coordinates(0, start)
        self.index = 0
        self.end = end

    def seek(mut self, position: Int):
        # Only called inside [start, end). Jump over whole operations when
        # crossing clipped intervals, including large N runs.
        while self.cursor.reference <= position:
            self.run = self.cursor.advance(self.ops[self.index])
            self.index += 1

    def indel(self, position: Int) -> Int:
        if position + 1 != self.cursor.reference or self.index == len(self.ops):
            return 0
        var n = 0
        if self.ops[self.index].kind == CigarKind.DELETION:
            if self.run.op.kind != CigarKind.DELETION:
                for i in range(self.index, len(self.ops)):
                    if self.ops[i].kind != CigarKind.DELETION:
                        break
                    n -= self.ops[i].length
        else:
            for i in range(self.index, len(self.ops)):
                var op = self.ops[i]
                if op.kind == CigarKind.INSERTION:
                    n += op.length
                elif op.kind != CigarKind.PAD:
                    break
        return n


@fieldwise_init
struct PileupEntry[o: ImmOrigin, e: Int](ImplicitlyCopyable):
    """One alignment covering a column. Borrowed until the next advance."""

    var _slot: Pointer[_Active[Self.e], Self.o]
    var _position: Int

    def record(self) -> ref[Self.o] AlignmentRecord[Self.e]:
        """Borrow the entire encoded alignment."""
        return self._slot[].row

    def kind(self) -> CigarKind:
        """Return the operation covering the current reference base."""
        return self._slot[].run.op.kind

    def query_position(self) -> Optional[Int]:
        """Stored sequence offset, absent for D and N even if SEQ exists."""
        var run = self._slot[].run
        return run.pair(self._position - run.reference).query

    def base(self) -> Optional[Byte]:
        """Return the ASCII base if aligned and available."""
        if case .some(q) = self.query_position():
            var bases = self.record().sequence()
            if q < len(bases):
                return bases._byte_at(q)
        return None

    def quality(self) -> Optional[Byte]:
        """Return the numeric Phred score if aligned and available."""
        if case .some(q) = self.query_position():
            if q < self._slot[].quality_length:
                ref row = self.record()
                comptime if Self.e == BAM:
                    return row._data[Int(row._layout.bounds.qual) + q]
                else:
                    return row._layout.quality_view[Self.e](
                        Span(row._data)
                    )._byte_at(q)
        return None

    def is_deletion(self) -> Bool:
        """True only for D."""
        return self.kind() == CigarKind.DELETION

    def is_refskip(self) -> Bool:
        """True only for N."""
        return self.kind() == CigarKind.SKIP

    def is_head(self) -> Bool:
        """Whether this is the alignment's first reference position."""
        return self._position == Int(self.record()._core().pos)

    def is_tail(self) -> Bool:
        """Whether this is the alignment's final reference position."""
        return self._position + 1 == self._slot[].end

    def indel(self) -> Int:
        """Length immediately after this base, positive for I, negative for D.
        """
        return self._slot[].indel(self._position)

    def insertion_start(self) -> Optional[Int]:
        """Query offset of the following insertion, including after D or N."""
        if self.indel() > 0:
            return self._slot[].cursor.query
        return None


@fieldwise_init
struct PileupColumn[o: ImmOrigin, a: ImmOrigin, e: Int](
    ImplicitlyCopyable, Sized
):
    """Entries in file order at one zero-based reference coordinate."""

    var reference_id: Int
    var position: Int
    var _slots: Span[_Active[Self.e], Self.o]
    var _active: Span[Int, Self.a]

    def __len__(self) -> Int:
        """Count all covering alignments, including D and N."""
        return len(self._active)

    def __iter__(self) -> _Entries[Self.o, Self.a, Self.e]:
        """Visit the entries while the column is valid."""
        return _Entries(self, 0)


@fieldwise_init
struct _Entries[o: ImmOrigin, a: ImmOrigin, e: Int](Iterator):
    comptime Element = PileupEntry[Self.o, Self.e]
    var column: PileupColumn[Self.o, Self.a, Self.e]
    var index: Int

    def __next__(mut self) raises StopIteration -> Self.Element:
        if self.index == len(self.column):
            raise StopIteration()
        var i = self.column._active[self.index]
        self.index += 1
        return PileupEntry(
            Pointer(to=self.column._slots[i]), self.column.position
        )


struct _Sweep[e: Int](Movable):
    # The active index vector preserves input order across slot reuse.
    var slots: List[_Active[Self.e]]
    var active: List[Int]
    var free: List[Int]

    def __init__(out self):
        self.slots = List[_Active[Self.e]]()
        self.active = List[Int]()
        self.free = List[Int]()

    def add(
        mut self,
        mut row: AlignmentRecord[Self.e],
        start: Int,
        end: Int,
        cigar: _Slice,
        stats: _CigarStats,
    ) raises:
        if not len(self.free):
            self.free.append(len(self.slots))
            self.slots.append(_Active[Self.e]())
        var i = self.free.pop()
        self.slots[i].reset(row, start, end, cigar, stats)
        self.active.append(i)

    def advance(mut self, position: Int):
        var count = 0
        for j in range(len(self.active)):
            var i = self.active[j]
            if self.slots[i].end <= position:
                self.free.append(i)
            else:
                self.slots[i].seek(position)
                self.active[count] = i
                count += 1
        while len(self.active) > count:
            _ = self.active.pop()


struct Pileup[R: _AlignmentReader](Movable):
    """Stream covered reference columns with one lookahead and reusable slots.
    """

    comptime e = Self.R.encoding
    var _src: Self.R
    var _sweep: _Sweep[Self.e]
    var _pending: AlignmentRecord[Self.e]
    var _pending_id: Int
    var _pending_start: Int
    var _pending_end: Int
    var _cigar: _Slice
    var _stats: _CigarStats
    var _reference_id: Int
    var _next_position: Int
    var _window: Int
    var _failed: Bool

    def __init__(out self, var src: Self.R):
        self._src = src^
        self._sweep = _Sweep[Self.e]()
        self._pending = AlignmentRecord[Self.e]()
        self._pending_id = -1
        self._pending_start = -1
        self._cigar = _Slice(0, 0)
        self._stats = _CigarStats(0, 0, 0)
        self._pending_end = 0  # No lookahead yet. EOF is -1.
        self._reference_id = -1
        self._next_position = 0
        self._window = 0
        self._failed = False

    def _read_ahead(mut self) raises:
        while self._src.read_into(self._pending):
            if self._pending.flags().is_unmapped():
                continue
            var tid = self._pending.reference_id().or_else(-1)
            var pos = self._pending.position().or_else(-1)
            if tid < 0 or pos < 0:
                raise Error(
                    "Pileup requires a reference dictionary and positioned"
                    " mapped records"
                )
            if tid < self._pending_id or (
                tid == self._pending_id and pos < self._pending_start
            ):
                raise Error("Pileup input is not coordinate sorted")
            self._pending_id = tid
            self._pending_start = pos
            # Keep offsets rather than a borrow into the movable pending row.
            # A clipped row may never need an operation buffer.
            comptime if Self.e == BAM:
                var data = self._pending.view()._data
                var bounds = self._pending._layout.bounds
                self._cigar = bounds.logical_cigar[False](data)
                self._stats = _cigar_stats(
                    self._cigar.get(data), bounds.sequence_length()
                )
            else:
                self._cigar = self._pending._layout.cigar
                self._stats = self._pending._layout.stats
            self._pending_end = pos + self._stats.span
            if self._pending_end > pos:
                return
        self._pending_end = -1

    def _advance(mut self) raises -> Bool:
        if self._pending_end == 0:
            self._read_ahead()
        while True:
            # Empty coverage jumps directly to the next start. A query may
            # then advance farther, to the next normalized output window.
            if not len(self._sweep.active):
                if self._pending_end < 0:
                    return False
                self._reference_id = self._pending_id
                self._next_position = self._pending_start
            self._next_position = self._src._pileup_target(
                self._reference_id, self._next_position, self._window
            )
            # Load every tie before exposing a column. Records skipped
            # entirely by a window jump never need an active slot.
            while (
                self._pending_end >= 0
                and self._pending_id == self._reference_id
                and self._pending_start <= self._next_position
            ):
                if self._pending_end > self._next_position:
                    self._sweep.add(
                        self._pending,
                        self._pending_start,
                        self._pending_end,
                        self._cigar,
                        self._stats,
                    )
                self._read_ahead()
            self._sweep.advance(self._next_position)
            if len(self._sweep.active):
                self._next_position += 1
                return True

    def next_column(
        mut self,
    ) raises -> Optional[
        PileupColumn[
            type_of(Span(self._sweep.slots)).origin,
            type_of(Span(self._sweep.active)).origin,
            Self.e,
        ]
    ]:
        """Borrow a column. EOF returns None. Read and sorting errors propagate.
        """
        if self._failed:
            raise Error("Cannot resume pileup after an input error")
        self._failed = True
        var available = self._advance()
        self._failed = False
        if not available:
            return None
        return PileupColumn(
            self._reference_id,
            self._next_position - 1,
            Span(self._sweep.slots),
            Span(self._sweep.active),
        )
