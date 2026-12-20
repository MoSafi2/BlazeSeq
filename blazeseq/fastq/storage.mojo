from std.memory import MaybeUninit, unsafe_memcpy
from std.memory.alloc import alloc, Layout, ManagedAllocation
from std.sys import size_of


struct Store[T: TrivialRegisterPassable](Copyable, Movable, Sized):
    var a: ManagedAllocation[Self.T]
    var used: Int

    def __init__(out self, n: Int):
        self.a = alloc(Layout[Self.T](length=n)).into_managed()
        self.used = 0

    @inline(.always)
    def span(self) -> Span[Self.T, type_of(self.a.unsafe_span()).origin]:
        var s = Span(
            unsafe_ptr=self.a.unsafe_ptr().unsafe_bitcast[
                MaybeUninit[Self.T]
            ](),
            length=self.used,
        )
        return s.unsafe_assume_init()

    def __len__(self) -> Int:
        return self.used

    def __init__(out self, *, copy: Self):
        self = Self(copy.used)
        self.extend(copy.span())

    @staticmethod
    @inline(.always)
    def _pack(
        a: Span[Self.T, _], b: Span[Self.T, _], c: Span[Self.T, _]
    ) -> Self:
        # Allocate once for all three fields. Check the sum before computing
        # any offsets or writing the uninitialized tail.
        from std.os import abort

        comptime limit = Int.max // size_of[Self.T]()
        if len(a) > limit - len(b) or len(a) + len(b) > limit - len(c):
            abort("Record size overflow")
        var dst = Self(len(a) + len(b) + len(c))
        dst._append_reserved(a)
        dst._append_reserved(b)
        dst._append_reserved(c)
        return dst^

    def reserve(mut self, n: Int):
        if n > len(self.a):
            self.grow(n)

    @inline(.never)
    def grow(mut self, n: Int):
        var a = alloc(
            Layout[Self.T](
                length=max(
                    n,
                    2 * len(self.a) if len(self.a)
                    <= Int.max // size_of[Self.T]() // 2 else n,
                )
            )
        ).into_managed()
        unsafe_memcpy(
            dest=a.unsafe_ptr(), src=self.a.unsafe_ptr(), count=self.used
        )
        self.a = a^

    @inline(.always)
    def extend(mut self, s: Span[Self.T, _]):
        if self.used + len(s) > len(self.a):
            self.grow(self.used + len(s))
        self._append_reserved(s)

    @inline(.always)
    def _append_reserved(mut self, s: Span[Self.T, _]):
        """Caller has reserved the full destination range before entry."""
        from std.os import abort

        if self.used > len(self.a) - len(s):
            abort("Invalid record capacity")
        if len(s) > 0:
            unsafe_memcpy(
                dest=self.a.unsafe_ptr().unsafe_offset(self.used),
                src=s.unsafe_ptr(),
                count=len(s),
            )
        self.used += len(s)

    @inline(.always)
    def push(mut self, x: Self.T):
        if self.used == len(self.a):
            self.grow(self.used + 1)
        self.a.unsafe_ptr().unsafe_offset(self.used).unsafe_write(x)
        self.used += 1

    def __getitem__(self, index: Int) -> Self.T:
        return self.span()[index]
