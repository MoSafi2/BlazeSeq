"""Zero-based projection between stored query offsets and reference positions."""

from .fields import CigarIterator, CigarKind, CigarOp


@fieldwise_init
struct AlignedPair(ImplicitlyCopyable):
    """One CIGAR step. I/S lack a reference coordinate, D/N lack a query."""

    var query: Optional[Int]
    """Zero-based query offset, absent when the operation consumes no query
    base.
    """
    var reference: Optional[Int]
    """Zero-based reference offset, absent when the operation consumes no
    reference base.
    """
    var kind: CigarKind
    """CIGAR operation responsible for this projection."""


@fieldwise_init
struct AlignedBlock(ImplicitlyCopyable):
    """One ungapped M, = or X run with half-open query and reference spans."""

    var query_start: Int
    """First zero-based query offset of the block."""
    var reference_start: Int
    """First zero-based reference offset of the block."""
    var length: Int
    """Number of aligned bases in this block."""
    var kind: CigarKind
    """CIGAR operation responsible for this projection."""


@fieldwise_init
struct _Run(ImplicitlyCopyable):
    var query: Int
    var reference: Int
    var op: CigarOp

    def pair(self, offset: Int) -> AlignedPair:
        var q: Optional[Int] = None
        var r: Optional[Int] = None
        if self.op.kind.consumes_query():
            q = self.query + offset
        if self.op.kind.consumes_reference():
            r = self.reference + offset
        return AlignedPair(q, r, self.op.kind)

    def advance(mut self, op: CigarOp):
        if self.op.kind.consumes_query():
            self.query += self.op.length
        if self.op.kind.consumes_reference():
            self.reference += self.op.length
        self.op = op


@fieldwise_init
struct _Blocks[I: CigarIterator](IterableOwned, Iterator):
    comptime Element = AlignedBlock
    comptime IteratorOwnedType = Self

    var ops: Self.I
    var current: _Run

    def __iter__(var self) -> Self:
        """Iterate from the current cursor position."""
        return self^

    def __next__(mut self) raises StopIteration -> AlignedBlock:
        """Return the next aligned block or raise StopIteration at the end."""
        while True:
            self.advance()
            var run = self.current
            if (
                run.op.kind.consumes_query()
                and run.op.kind.consumes_reference()
            ):
                return AlignedBlock(
                    run.query, run.reference, run.op.length, run.op.kind
                )

    def advance(mut self) raises StopIteration:
        """Advance to the next nonempty operation consuming query or
        reference bases.
        """
        if self.current.reference < 0:
            raise StopIteration()
        while True:
            var op = self.ops.__next__()
            if op.length and (
                op.kind.consumes_reference() or op.kind.consumes_query()
            ):
                self.current.advance(op)
                return

    def project(
        var self, pos: Int, *, from_query: Bool
    ) -> Optional[AlignedPair]:
        """Map a zero-based position from the selected axis to an aligned
        pair, returning None when outside the alignment.
        """
        if pos < 0:
            return None
        while True:
            try:
                self.advance()
            except:
                return None
            var run = self.current
            var start = run.query if from_query else run.reference
            if pos < start:
                break
            var consumes = (
                run.op.kind.consumes_query() if from_query else run.op.kind.consumes_reference()
            )
            if consumes and pos - start < run.op.length:
                return run.pair(pos - start)
        return None


@fieldwise_init
struct _Pairs[I: CigarIterator](IterableOwned, Iterator):
    comptime Element = AlignedPair
    comptime IteratorOwnedType = Self

    var runs: _Blocks[Self.I]
    var gaps: Bool
    var offset: Int

    def __iter__(var self) -> Self:
        """Iterate from the current cursor position."""
        return self^

    def __next__(mut self) raises StopIteration -> AlignedPair:
        """Return the next aligned query and reference offsets. Include gaps
        only when requested.
        """
        while self.offset == self.runs.current.op.length:
            self.runs.advance()
            self.offset = 0
            var kind = self.runs.current.op.kind
            if not self.gaps and not (
                kind.consumes_query() and kind.consumes_reference()
            ):
                self.offset = self.runs.current.op.length
        self.offset += 1
        return self.runs.current.pair(self.offset - 1)
