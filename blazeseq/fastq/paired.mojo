"""Positionally matched FASTQ reads. Scope exit never drains either source."""

from blazeseq.fastq.reader import FastqReader
from blazeseq.fastq.record import FastqView
from blazeseq.io.parallel import budget
from blazeseq.io import Reader, FileReader, GzipReader


@fieldwise_init
struct PairError(Copyable, Writable):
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
    var left: FastqReader[Self.L]
    var right: FastqReader[Self.R]
    var count: Int
    var finished: Bool
    var failure: Optional[PairError]

    def __init__(
        out self,
        var left: Self.L,
        var right: Self.R,
        *,
        schema: String = "generic",
    ) raises:
        self.left = FastqReader[Self.L](left^, schema)
        self.right = FastqReader[Self.R](right^, schema)
        self.count = 0
        self.finished = False
        self.failure = None

    def __init__(
        out self: PairedFastqReader[
            GzipReader[FileReader], GzipReader[FileReader]
        ],
        left: String,
        right: String,
        *,
        threads: Int = 1,
        schema: String = "generic",
    ) raises:
        var a = GzipReader[FileReader](left)
        var b = GzipReader[FileReader](right)
        if threads < 0 or threads > 4294967295:
            raise Error("Invalid thread count")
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
        self = type_of(self)(a^, b^, schema=schema)

    def check(self) raises PairError:
        if self.failure:
            raise self.failure.value().copy()

    def next_view(
        mut self,
    ) raises PairError -> Optional[
        Tuple[
            FastqView[origin=type_of(self.left.src.reader.view()).origin],
            FastqView[origin=type_of(self.right.src.reader.view()).origin],
        ]
    ]:
        self.check()
        if self.finished:
            return None
        var side = 1
        try:
            var x = self.left.next_view()
            side = 2
            var y = self.right.next_view()
            if Bool(x) != Bool(y):
                self.failure = PairError(
                    PairError.MISMATCH,
                    self.count + 1,
                    2 if x else 1,
                    "Shorter input",
                )
            elif not x:
                self.finished = True
                return None
            else:
                self.count += 1
                return (x.take(), y.take())
        except e:
            self.failure = PairError(
                PairError.READ, self.count + 1, side, String(e)
            )
        raise self.failure.value().copy()

    def __enter__(mut self) -> _Pairs[Self.L, Self.R, origin_of(self)]:
        return _Pairs(Pointer(to=self))

    def __exit__[E: Movable](self, error: E) -> Bool:
        return False

    def __exit__(self) raises PairError:
        self.check()
        if not self.finished:
            raise PairError(
                PairError.INCOMPLETE, self.count + 1, 0, "Incomplete traversal"
            )


@fieldwise_init
struct _Pairs[L: Reader, R: Reader, o: MutOrigin](Movable):
    var p: Pointer[PairedFastqReader[Self.L, Self.R], Self.o]

    def __iter__(self) -> Self:
        return Self(self.p)

    def __next__(
        mut self,
    ) raises StopIteration -> Tuple[
        FastqView[origin=type_of(self.p[].left.src.reader.view()).origin],
        FastqView[origin=type_of(self.p[].right.src.reader.view()).origin],
    ]:
        var pair: type_of(self.p[].next_view())
        try:
            pair = self.p[].next_view()
        except:
            raise StopIteration()
        if not pair:
            raise StopIteration()
        return pair.take()
