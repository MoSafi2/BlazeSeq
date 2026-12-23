"""Zero-based projection between stored query offsets and reference positions."""

from .fields import CigarIterator, CigarKind, CigarOp


@fieldwise_init
struct AlignedPair(ImplicitlyCopyable):
    """One CIGAR step. I/S lack a reference coordinate, D/N lack a query."""

    var query: Optional[Int]
    var reference: Optional[Int]
    var kind: CigarKind


@fieldwise_init
struct AlignedBlock(ImplicitlyCopyable):
    """One ungapped M, = or X run with half-open query and reference spans."""

    var query_start: Int
    var reference_start: Int
    var length: Int
    var kind: CigarKind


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


@fieldwise_init
struct _Coordinates(ImplicitlyCopyable):
    # Value state only. It also works in a movable pileup slot without
    # retaining an iterator into the slot's own CIGAR.
    var query: Int
    var reference: Int

    def advance(mut self, op: CigarOp) -> _Run:
        var run = _Run(self.query, self.reference, op)
        if op.kind.consumes_query():
            self.query += op.length
        if op.kind.consumes_reference():
            self.reference += op.length
        return run


@fieldwise_init
struct _Runs[I: CigarIterator](IterableOwned, Iterator):
    comptime Element = _Run
    comptime IteratorOwnedType = Self
    var ops: Self.I
    var cursor: _Coordinates

    def __iter__(var self) -> Self:
        return self^

    def __next__(mut self) raises StopIteration -> _Run:
        if self.cursor.reference < 0:
            raise StopIteration()
        while True:
            var run = self.cursor.advance(self.ops.__next__())
            if run.op.length and (
                run.op.kind.consumes_reference() or run.op.kind.consumes_query()
            ):
                return run

    def project(
        var self, pos: Int, *, from_query: Bool
    ) -> Optional[AlignedPair]:
        if pos < 0:
            return None
        for run in self^:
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
struct _Blocks[I: CigarIterator](IterableOwned, Iterator):
    comptime Element = AlignedBlock
    comptime IteratorOwnedType = Self
    var runs: _Runs[Self.I]

    def __iter__(var self) -> Self:
        return self^

    def __next__(mut self) raises StopIteration -> AlignedBlock:
        while True:
            var run = self.runs.__next__()
            if (
                run.op.kind.consumes_query()
                and run.op.kind.consumes_reference()
            ):
                return AlignedBlock(
                    run.query, run.reference, run.op.length, run.op.kind
                )


@fieldwise_init
struct _Pairs[I: CigarIterator](IterableOwned, Iterator):
    comptime Element = AlignedPair
    comptime IteratorOwnedType = Self
    var runs: _Runs[Self.I]
    var gaps: Bool
    var current: _Run
    var offset: Int

    def __iter__(var self) -> Self:
        return self^

    def __next__(mut self) raises StopIteration -> AlignedPair:
        while self.offset == self.current.op.length:
            self.current = self.runs.__next__()
            self.offset = 0
            var kind = self.current.op.kind
            if not self.gaps and not (
                kind.consumes_query() and kind.consumes_reference()
            ):
                self.offset = self.current.op.length
        self.offset += 1
        return self.current.pair(self.offset - 1)
