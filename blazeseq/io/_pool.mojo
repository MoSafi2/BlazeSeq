"""Bounded two-lane pool. One producer also retires slots in input order."""

from std.ffi import external_call
from std.os import abort
from std.memory import OwnedPointer
from std.sys.info import CompilationTarget


trait _Task(Deinitable, Movable):
    def run(mut self):
        ...


# pthread objects are opaque and address-sensitive. LP64 Linux and Darwin
# mutexes and conditions fit in 128 bytes with 8-byte alignment. Initialize
# only after the state reaches its final heap address.
comptime _Opaque = Array[UInt64, 16]


@fieldwise_init
struct _Ring(ImplicitlyCopyable):
    var base: Int
    var width: Int
    var head: Int
    var count: Int

    def next(self) -> Int:
        return self.base + (self.head + self.count) % self.width

    def front(self) -> Int:
        return self.base + self.head

    def pop(mut self):
        self.head = (self.head + 1) % self.width
        self.count -= 1


struct _Lane(Movable):
    var ids: List[Int]
    var head: Int
    var count: Int

    def __init__(out self, capacity: Int):
        self.ids = List[Int](length=capacity, fill=0)
        self.head = 0
        self.count = 0

    def push(mut self, i: Int):
        self.ids[(self.head + self.count) % len(self.ids)] = i
        self.count += 1

    def pop(mut self) -> Int:
        var i = self.ids[self.head]
        self.head = (self.head + 1) % len(self.ids)
        self.count -= 1
        return i


struct _State[T: _Task](Movable):
    var mutex: _Opaque
    var work: _Opaque
    var completion: _Opaque
    var jobs: List[Self.T]
    var input: _Lane
    var fields: _Lane
    var pending: List[Bool]
    var prefer_input: Bool
    var waiting: Int
    var stop: Bool

    def __init__(out self, var jobs: List[Self.T]):
        self.mutex = _Opaque(fill=0)
        self.work = _Opaque(fill=0)
        self.completion = _Opaque(fill=0)
        self.input = _Lane(len(jobs))
        self.fields = _Lane(len(jobs))
        self.pending = List[Bool](length=len(jobs), fill=False)
        self.jobs = jobs^
        self.prefer_input = True
        self.waiting = -1
        self.stop = False


comptime _Handle[T: _Task] = Pointer[_State[T], MutUntrackedOrigin]


def _check(rc: Int32):
    # Cannot safely free storage after a failed join or broken mutex.
    if rc != 0:
        abort("reader worker synchronization failed")


def _lock[T: _Task](p: _Handle[T]):
    _check(external_call["pthread_mutex_lock", Int32](Pointer(to=p[].mutex)))


def _unlock[T: _Task](p: _Handle[T]):
    _check(external_call["pthread_mutex_unlock", Int32](Pointer(to=p[].mutex)))


def _execute[T: _Task](p: _Handle[T], i: Int):
    # Claimed under the mutex. The list is never resized and a slot is
    # exclusively owned until pending[i] is cleared under the same mutex.
    p[].jobs.unsafe_ptr().unsafe_offset(i)[].run()
    _lock(p)
    p[].pending[i] = False
    if p[].waiting == i:
        _check(
            external_call["pthread_cond_signal", Int32](
                Pointer(to=p[].completion)
            )
        )
    _unlock(p)


def _worker[T: _Task](p: _Handle[T]) -> Int:
    while True:
        _lock(p)
        while not p[].stop and not (p[].input.count or p[].fields.count):
            _check(
                external_call["pthread_cond_wait", Int32](
                    Pointer(to=p[].work), Pointer(to=p[].mutex)
                )
            )
        if p[].stop:
            _unlock(p)
            return 0
        var i: Int
        if p[].input.count and (p[].prefer_input or not p[].fields.count):
            i = p[].input.pop()
            p[].prefer_input = False
        else:
            i = p[].fields.pop()
            p[].prefer_input = True
        _unlock(p)
        _execute(p, i)


struct _Pool[T: _Task](Movable):
    """Fixed slots and two FIFO queues. The waiting caller is one worker."""

    var _state: OwnedPointer[_State[Self.T]]
    var _threads: List[Int]
    var _active: Bool

    def __init__(out self, var jobs: List[Self.T], workers: Int) raises:
        comptime assert (
            CompilationTarget.is_linux() or CompilationTarget.is_macos()
        )
        self._state = OwnedPointer(_State[Self.T](jobs^))
        self._threads = List[Int]()
        self._active = False
        if workers == 1:
            return
        var p = self._ptr()
        if external_call["pthread_mutex_init", Int32](
            Pointer(to=p[].mutex), Int(0)
        ):
            raise Error("Cannot initialize reader worker mutex")
        if external_call["pthread_cond_init", Int32](
            Pointer(to=p[].work), Int(0)
        ):
            _check(
                external_call["pthread_mutex_destroy", Int32](
                    Pointer(to=p[].mutex)
                )
            )
            raise Error("Cannot initialize reader work condition")
        if external_call["pthread_cond_init", Int32](
            Pointer(to=p[].completion), Int(0)
        ):
            _check(
                external_call["pthread_cond_destroy", Int32](
                    Pointer(to=p[].work)
                )
            )
            _check(
                external_call["pthread_mutex_destroy", Int32](
                    Pointer(to=p[].mutex)
                )
            )
            raise Error("Cannot initialize reader completion condition")
        self._active = True
        for _ in range(workers - 1):
            var t = 0
            if external_call["pthread_create", Int32](
                Pointer(to=t), Int(0), _worker[Self.T], p
            ):
                self.close()
                raise Error("Cannot start reader worker")
            self._threads.append(t)

    def _ptr(mut self) -> _Handle[Self.T]:
        # Only this object exports the pointer, and joins before freeing it.
        return Pointer(to=self._state[]).unsafe_origin_cast[
            MutUntrackedOrigin
        ]()

    def slot(mut self, i: Int) -> ref[origin_of(self._state[].jobs[0])] Self.T:
        return self._state[].jobs[i]

    def submit(mut self, i: Int, input: Bool):
        if not self._active:
            self._state[].jobs[i].run()
            return
        var p = self._ptr()
        _lock(p)
        p[].pending[i] = True
        if input:
            p[].input.push(i)
        else:
            p[].fields.push(i)
        _check(
            external_call["pthread_cond_signal", Int32](Pointer(to=p[].work))
        )
        _unlock(p)

    def ready(mut self, i: Int) -> Bool:
        if not self._active:
            return True
        var p = self._ptr()
        _lock(p)
        var done = not p[].pending[i]
        _unlock(p)
        return done

    def wait(mut self, i: Int):
        if not self._active:
            return
        var p = self._ptr()
        _lock(p)
        while p[].pending[i]:
            # Claim the requested job if it is still queued. Each lane
            # retires in FIFO order, so it can only be at the head.
            if p[].input.count and p[].input.ids[p[].input.head] == i:
                _ = p[].input.pop()
                _unlock(p)
                _execute(p, i)
                return
            if p[].fields.count and p[].fields.ids[p[].fields.head] == i:
                _ = p[].fields.pop()
                _unlock(p)
                _execute(p, i)
                return
            p[].waiting = i
            _check(
                external_call["pthread_cond_wait", Int32](
                    Pointer(to=p[].completion), Pointer(to=p[].mutex)
                )
            )
            p[].waiting = -1
        _unlock(p)

    def close(mut self):
        if not self._active:
            return
        var p = self._ptr()
        _lock(p)
        p[].stop = True
        _check(
            external_call["pthread_cond_broadcast", Int32](Pointer(to=p[].work))
        )
        _unlock(p)
        for t in self._threads:
            _check(external_call["pthread_join", Int32](t, Int(0)))
        _check(
            external_call["pthread_cond_destroy", Int32](
                Pointer(to=p[].completion)
            )
        )
        _check(
            external_call["pthread_cond_destroy", Int32](Pointer(to=p[].work))
        )
        _check(
            external_call["pthread_mutex_destroy", Int32](Pointer(to=p[].mutex))
        )
        self._active = False

    def __deinit__(deinit self):
        self.close()
