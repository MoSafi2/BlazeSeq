"""Positionally matched FASTQ reads. Scope exit never drains either source."""

from blazeseq.fastq.reader import FastqReader, _validate_limits
from blazeseq.CONSTS import DEFAULT_CAPACITY, FASTQ_MAX_CAPACITY
from blazeseq.fastq.record import FastqView
from blazeseq.io.parallel import budget
from blazeseq.io import Readable, GzipDecoder


@fieldwise_init
struct PairError(Copyable, Writable):
    """Failure of a paired read, including the pair number and affected mate.

    Use kind to distinguish MISMATCH (one mate ended early), READ (inspect side
    and detail) and INCOMPLETE (iteration stopped early). The number is
    one-based. A side of zero applies to the pair as a whole.
    """

    comptime MISMATCH = 1
    """One stream ended before its mate."""
    comptime INCOMPLETE = 2
    """Iteration ended before both streams reached EOF."""
    comptime READ = 3
    """A mate could not be read or parsed."""
    var kind: Int
    """Failure category, one of MISMATCH, INCOMPLETE or READ."""
    var number: Int
    """One-based pair number at the failure."""
    var side: Int
    """Affected mate, 1 or 2, or zero for a pair-wide issue."""
    var detail: String
    """Diagnostic message without the pair number."""

    def write_to(self, mut writer: Some[Writer]):
        """Write the diagnostic with the pair number and affected mate, if
        known.
        """
        writer.write(self.detail, " at pair ", self.number)
        if self.side:
            writer.write(" (R", self.side, ")")
        if self.kind == Self.INCOMPLETE:
            writer.write(
                ". Read both mates to EOF or use next_view() for a preview."
            )


struct PairedFastqReader[
    L: Readable = GzipDecoder[], R: Readable = GzipDecoder[]
](Movable):
    """Read two FASTQ streams in lockstep by position. IDs are not compared.

    For example, IDs A,B in R1 and B,A in R2 produce pairs (A,B) and (B,A).
    Compare normalized identifiers yourself when mate identity matters.

    Use next_view() to allow early stopping. A with block checks on normal
    exit that both streams reached EOF. Breaking early raises PairError
    without draining the remaining input.

    ```mojo
    from blazeseq import PairedFastqReader

    var reader = PairedFastqReader("R1.fq.gz", "R2.fq.gz")
    with reader as pairs:
        for left, right in pairs:
            print(left.id(), right.id())
    ```
    """

    var _left: FastqReader[Self.L]
    var _right: FastqReader[Self.R]
    var _count: Int
    var _finished: Bool
    var _failure: Optional[PairError]

    def __init__(
        out self,
        var left: Self.L,
        var right: Self.R,
        *,
        schema: String = "generic",
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = FASTQ_MAX_CAPACITY,
    ) raises:
        """Take two byte readers at their current positions. Both mates use the
        same schema and buffer limits.
        """
        self._left = FastqReader[Self.L](
            left^, schema, capacity=capacity, max_capacity=max_capacity
        )
        self._right = FastqReader[Self.R](
            right^, schema, capacity=capacity, max_capacity=max_capacity
        )
        self._count = 0
        self._finished = False
        self._failure = None

    def __init__(
        out self: PairedFastqReader[GzipDecoder[], GzipDecoder[]],
        left: String,
        right: String,
        *,
        threads: Int = 1,
        schema: String = "generic",
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = FASTQ_MAX_CAPACITY,
    ) raises:
        """Open both files with one shared decompression thread budget. Both mates
        must use the selected quality schema.
        """
        _validate_limits(capacity, max_capacity)
        if threads < 0 or threads > 4294967295:
            raise Error("Invalid thread count")
        # A FIFO producer may open both mates before sending either header.
        # Acquire both handles in R1/R2 order before probing for gzip.
        var first = open(left, "r")
        var second = open(right, "r")
        self = type_of(self)(
            first^,
            second^,
            threads=threads,
            schema=schema,
            capacity=capacity,
            max_capacity=max_capacity,
        )

    def __init__(
        out self: PairedFastqReader[GzipDecoder[], GzipDecoder[]],
        var left: FileHandle,
        var right: FileHandle,
        *,
        threads: Int = 1,
        schema: String = "generic",
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = FASTQ_MAX_CAPACITY,
    ) raises:
        """Take ownership of both mates and share the decompression budget."""
        _validate_limits(capacity, max_capacity)
        if threads < 0 or threads > 4294967295:
            raise Error("Invalid thread count")
        var a = GzipDecoder(left^)
        var b = GzipDecoder(right^)
        if threads != 1:
            var x = a.eligible()
            var y = b.eligible()
            if x or y:
                var n = budget(threads)
                if x and y:
                    a.enable((n + 1) // 2)
                    b.enable(n // 2)
                elif x:
                    a.enable(n - Int(Bool(b.engine)))
                else:
                    b.enable(n - Int(Bool(a.engine)))
        self = type_of(self)(
            a^, b^, schema=schema, capacity=capacity, max_capacity=max_capacity
        )

    def check(self) raises PairError:
        """Raise a stored pairing or read error without consuming more input."""
        if self._failure:
            raise self._failure.value().copy()

    def next_view(
        mut self,
    ) raises PairError -> Optional[
        Tuple[
            FastqView[origin=type_of(self._left.src.reader.view()).origin],
            FastqView[origin=type_of(self._right.src.reader.view()).origin],
        ]
    ]:
        """Borrow a pair of reads at the same ordinal position.

        IDs are not compared. Process both views before the next call.
        Read until None to check that the files have equal record counts.
        A single call is useful for previewing a pair without that guarantee.

        Returns:
            Left and right views, or None when both files end together.

        Raises:
            PairError: A read failed or only one input ended. The error
                identifies the pair number and side. Later calls repeat it.

        ```mojo
        from blazeseq import PairedFastqReader

        var pairs = PairedFastqReader("reads_R1.fq", "reads_R2.fq")
        if case .some(pair) = pairs.next_view():
            print(pair[0].id(), pair[1].id())
        ```
        """
        self.check()
        if self._finished:
            return None
        var side = 1
        try:
            var x = self._left.next_view()
            side = 2
            var y = self._right.next_view()
            if Bool(x) != Bool(y):
                self._failure = PairError(
                    PairError.MISMATCH,
                    self._count + 1,
                    2 if x else 1,
                    "Shorter input",
                )
            elif not x:
                self._finished = True
                return None
            else:
                self._count += 1
                return (x.take(), y.take())
        except e:
            self._failure = PairError(
                PairError.READ, self._count + 1, side, String(e)
            )
        raise self._failure.value().copy()

    def __enter__(mut self) -> _Pairs[Self.L, Self.R, origin_of(self)]:
        """Begin checked iteration. Consume all pairs to verify matching
        stream lengths.
        """
        return _Pairs(Pointer(to=self))

    def __exit__[E: Movable](self, error: E) -> Bool:
        """Propagate the original exception without draining either stream."""
        return False

    def __exit__(self) raises PairError:
        """On normal exit, raise the stored failure or report incomplete
        iteration. Use `next_view()` outside a scope for intentional early
        exit.
        """
        self.check()
        if not self._finished:
            raise PairError(
                PairError.INCOMPLETE, self._count + 1, 0, "Incomplete traversal"
            )


@fieldwise_init
struct _Pairs[L: Readable, R: Readable, o: MutOrigin](Movable):
    var p: Pointer[PairedFastqReader[Self.L, Self.R], Self.o]

    def __iter__(self) -> Self:
        """Iterate from the current cursor position."""
        return Self(self.p)

    def __next__(
        mut self,
    ) raises StopIteration -> Tuple[
        FastqView[origin=type_of(self.p[]._left.src.reader.view()).origin],
        FastqView[origin=type_of(self.p[]._right.src.reader.view()).origin],
    ]:
        """Return the next pair of borrowed reads or raise StopIteration at
        the end.
        """
        var pair: type_of(self.p[].next_view())
        try:
            pair = self.p[].next_view()
        except:
            raise StopIteration()
        if not pair:
            raise StopIteration()
        return pair.take()
