"""Positionally matched FASTQ reads. Scope exit never drains either source."""

from std.pathlib import Path
from blazeseq.fastq.reader import FastqReader, _validate_limits
from blazeseq.CONSTS import DEFAULT_CAPACITY, FASTQ_MAX_CAPACITY
from blazeseq.fastq.record import FastqView
from blazeseq.io.parallel import budget
from blazeseq.io import Reader, FileReader, GzipReader


@fieldwise_init
struct PairError(Copyable, Writable):
    """Failure of a paired read, including the pair number and affected mate."""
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


struct PairedFastqReader[
    L: Reader = GzipReader[FileReader], R: Reader = GzipReader[FileReader]
](Movable):
    """Read two FASTQ streams in lockstep by position. IDs are not compared.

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
        """Take two byte readers and apply the same quality schema and buffer
        limits to both.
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
        out self: PairedFastqReader[
            GzipReader[FileReader], GzipReader[FileReader]
        ],
        left: String,
        right: String,
        *,
        threads: Int = 1,
        schema: String = "generic",
        capacity: Int = DEFAULT_CAPACITY,
        max_capacity: Int = FASTQ_MAX_CAPACITY,
    ) raises:
        """Open mate files with a shared decompression thread budget. Both
        streams use the same schema.
        """
        _validate_limits(capacity, max_capacity)
        if threads < 0 or threads > 4294967295:
            raise Error("Invalid thread count")
        # A FIFO producer may open both mates before sending either header.
        # Acquire both handles in R1/R2 order before probing for gzip.
        var left_file = FileReader(Path(left))
        var right_file = FileReader(Path(right))
        var a = GzipReader(left_file^)
        var b = GzipReader(right_file^)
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
        """Borrow the next pair until either stream advances. Return None
        only at joint EOF. Raise PairError for unequal counts or a read
        failure.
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
        """Report stored errors or incomplete iteration without draining
        either stream.
        """
        self.check()
        if not self._finished:
            raise PairError(
                PairError.INCOMPLETE, self._count + 1, 0, "Incomplete traversal"
            )


@fieldwise_init
struct _Pairs[L: Reader, R: Reader, o: MutOrigin](Movable):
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
