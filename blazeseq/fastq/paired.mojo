"""Positionally matched FASTQ reads. Scope exit never drains either source."""

from std.pathlib import Path
from blazeseq.fastq.reader import FastqReader, _validate_limits
from blazeseq.CONSTS import DEFAULT_CAPACITY, FASTQ_MAX_CAPACITY
from blazeseq.fastq.record import FastqView
from blazeseq.io.parallel import budget
from blazeseq.io import Reader, FileReader, GzipReader


@fieldwise_init
struct PairError(Copyable, Writable):
    """Identify an input failure, unequal mate counts or an incomplete traversal by pair number."""

    comptime MISMATCH = 1
    comptime INCOMPLETE = 2
    comptime READ = 3
    var kind: Int
    var number: Int
    var side: Int
    var detail: String

    def write_to(self, mut writer: Some[Writer]):
        writer.write(self.detail, " at pair ", self.number)
        if self.side:
            writer.write(" (R", self.side, ")")


struct PairedFastqReader[
    L: Reader = GzipReader[FileReader], R: Reader = GzipReader[FileReader]
](Movable):
    """Read mates in lockstep. Exhaust the scope to check counts. Names are not compared."""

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
        """Consume two byte sources in lockstep. Supply decompressed reads."""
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
        """Open two mate streams. The thread budget is shared between the two inputs."""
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
        """Rethrow any recorded pair failure without consuming another pair."""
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
        """Borrow the next pair. Raise PairError on mismatched counts or an input error."""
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
        return _Pairs(Pointer(to=self))

    def __exit__[E: Movable](self, error: E) -> Bool:
        return False

    def __exit__(self) raises PairError:
        self.check()
        if not self._finished:
            raise PairError(
                PairError.INCOMPLETE, self._count + 1, 0, "Incomplete traversal"
            )


@fieldwise_init
struct _Pairs[L: Reader, R: Reader, o: MutOrigin](Movable):
    var p: Pointer[PairedFastqReader[Self.L, Self.R], Self.o]

    def __iter__(self) -> Self:
        return Self(self.p)

    def __next__(
        mut self,
    ) raises StopIteration -> Tuple[
        FastqView[origin=type_of(self.p[]._left.src.reader.view()).origin],
        FastqView[origin=type_of(self.p[]._right.src.reader.view()).origin],
    ]:
        var pair: type_of(self.p[].next_view())
        try:
            pair = self.p[].next_view()
        except:
            raise StopIteration()
        if not pair:
            raise StopIteration()
        return pair.take()
