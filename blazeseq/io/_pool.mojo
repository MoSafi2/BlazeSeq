"""Bounded two-lane pool. A feeder submits input and the caller submits field work."""

from std.ffi import external_call
from std.os import abort
from std.memory import OwnedPointer
from std.sys.info import CompilationTarget


def _field_slots(workers: Int) -> Int:
    return 1 if workers == 1 else 2 * workers


trait _Task(Deinitable, Movable):
    def run(mut self):
        ...


# pthread objects are opaque and address-sensitive. LP64 Linux and Darwin
# mutexes and conditions fit in 128 bytes with 8-byte alignment. Initialize
# only after the state reaches its final heap address.
comptime _Opaque = Array[UInt64, 16]


# Mojo accepts one signature per C function in a program. The standard library
# and other packages pass the attributes as a pointer, which can't be null, so
# these make a default set instead of passing 0.
def _init_mutex(mutex: MutPointer[_Opaque, _]) -> Int32:
    var attr = _Opaque(fill=0)
    var p = attr.unsafe_ptr()
    var rc = external_call["pthread_mutexattr_init", Int32](p)
    if rc == 0:
        rc = external_call["pthread_mutex_init", Int32](mutex, p)
        _ = external_call["pthread_mutexattr_destroy", Int32](p)
    return rc


def _init_condition(condition: MutPointer[_Opaque, _]) -> Int32:
    var attr = _Opaque(fill=0)
    var p = attr.unsafe_ptr()
    var rc = external_call["pthread_condattr_init", Int32](p)
    if rc == 0:
        rc = external_call["pthread_cond_init", Int32](condition, p)
        _ = external_call["pthread_condattr_destroy", Int32](p)
    return rc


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


# Work borrows a stable slot until wait() or close(). This lets the BGZF
# layer share its workers with field decoding without depending on BAM.
comptime _Address = Pointer[Byte, MutUntrackedOrigin]


def _invoke[T: _Task](address: _Address):
    address.unsafe_bitcast[T]()[].run()


@fieldwise_init
struct _Work(ImplicitlyCopyable):
    var address: _Address
    var run: def(_Address) thin -> None


struct _State(Movable):
    var mutex: _Opaque
    var work: _Opaque
    var completion: _Opaque
    var jobs: List[Optional[_Work]]
    var input: _Lane
    var fields: _Lane
    var admitted: Int
    var prefer_input: Bool
    var waiting: Int
    var active: Bool
    var stop: Bool

    def __init__(out self, capacity: Int):
        self.mutex = _Opaque(fill=0)
        self.work = _Opaque(fill=0)
        self.completion = _Opaque(fill=0)
        self.input = _Lane(capacity)
        self.fields = _Lane(capacity)
        self.admitted = 0
        self.jobs = List[Optional[_Work]](length=capacity, fill=None)
        self.prefer_input = True
        self.waiting = -1
        self.active = False
        self.stop = False


comptime _Handle = Pointer[_State, MutUntrackedOrigin]


def _check(rc: Int32):
    # Cannot safely free storage after a failed join or broken mutex.
    if rc != 0:
        abort("reader worker synchronization failed")


def _lock(p: _Handle):
    _check(external_call["pthread_mutex_lock", Int32](Pointer(to=p[].mutex)))


def _unlock(p: _Handle):
    _check(external_call["pthread_mutex_unlock", Int32](Pointer(to=p[].mutex)))


def _notify_completion(p: _Handle):
    # The caller waits for a slot, the feeder for capacity. A signal
    # could wake the wrong one, leaving the other blocked indefinitely.
    _check(
        external_call["pthread_cond_broadcast", Int32](
            Pointer(to=p[].completion)
        )
    )


def _await_change(p: _Handle):
    _check(
        external_call["pthread_cond_wait", Int32](
            Pointer(to=p[].completion), Pointer(to=p[].mutex)
        )
    )


def _input_available(p: _Handle, width: Int) -> Bool:
    # Exactly one feeder. Only it can increase the admitted count.
    _lock(p)
    while p[].admitted >= width and not p[].stop:
        _await_change(p)
    var running = not p[].stop
    _unlock(p)
    return running


def _retire_input(p: _Handle, width: Int):
    _lock(p)
    debug_assert(0 < p[].admitted <= width, "Invalid input window")
    # A range-limited feeder can also be waiting for the last group to
    # retire before reading past the requested endpoint.
    if p[].admitted == width or p[].admitted == 1:
        _notify_completion(p)
    p[].admitted -= 1
    _unlock(p)


def _execute(p: _Handle, i: Int):
    # Claimed under the mutex. The list is never resized and a slot is
    # exclusively owned until jobs[i] is cleared under the same mutex.
    var job = p[].jobs.unsafe_ptr().unsafe_offset(i)[].value()
    job.run(job.address)
    _lock(p)
    p[].jobs[i] = None
    if p[].waiting == i:
        _notify_completion(p)
    _unlock(p)


def _worker(p: _Handle) -> Int:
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


def _submit[T: _Task](p: _Handle, i: Int, mut task: T, input: Bool):
    if not p[].active:
        task.run()
        return
    var addr = (
        Pointer(to=task)
        .unsafe_bitcast[Byte]()
        .unsafe_origin_cast[MutUntrackedOrigin]()
    )
    _lock(p)
    # Cancellation may have arrived while the feeder was reading.
    if p[].stop:
        _unlock(p)
        return
    debug_assert(not p[].jobs[i], "Slot still in use")
    p[].jobs[i] = _Work(addr, _invoke[T])
    if input:
        p[].admitted += 1
        p[].input.push(i)
    else:
        p[].fields.push(i)
    _check(external_call["pthread_cond_signal", Int32](Pointer(to=p[].work)))
    _unlock(p)


struct _Pool(Movable):
    """Fixed slots and two FIFO queues. The caller may help decode fields."""

    var _state: OwnedPointer[_State]
    var _threads: List[Int]
    var _feeder: Optional[Int]

    def __init__(out self, capacity: Int, workers: Int) raises:
        comptime assert (
            CompilationTarget.is_linux() or CompilationTarget.is_macos()
        )
        self._state = OwnedPointer(_State(capacity))
        self._threads = List[Int]()
        self._feeder = None
        if workers > 1:
            self.start(workers)

    def start(mut self, workers: Int) raises:
        # Keep the exported handle stable through seek and restart.
        debug_assert(not self._state[].active, "Worker pool already active")
        var p = self._ptr()
        if _init_mutex(Pointer(to=p[].mutex)):
            raise Error("Cannot initialize reader worker mutex")
        if _init_condition(Pointer(to=p[].work)):
            _check(
                external_call["pthread_mutex_destroy", Int32](
                    Pointer(to=p[].mutex)
                )
            )
            raise Error("Cannot initialize reader work condition")
        if _init_condition(Pointer(to=p[].completion)):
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
        p[].active = True
        for _ in range(workers - 1):
            var t = 0
            if external_call["pthread_create", Int32](
                Pointer(to=t), Int(0), _worker, p
            ):
                self.close()
                raise Error("Cannot start reader worker")
            self._threads.append(t)

    def active(self) -> Bool:
        return self._state[].active

    def start_feeder[
        T: Movable
    ](
        mut self,
        feed: def(Pointer[T, MutUntrackedOrigin]) thin -> Int,
        context: Pointer[T, MutUntrackedOrigin],
    ) raises:
        # The owner keeps context at a fixed address until close joins us.
        debug_assert(self.active() and not self._feeder, "Invalid feeder state")
        var thread = 0
        if external_call["pthread_create", Int32](
            Pointer(to=thread), Int(0), feed, context
        ):
            self.close()
            raise Error("Cannot start BGZF feeder")
        self._feeder = thread

    def _ptr(mut self) -> _Handle:
        # Only this object exports the pointer, and joins before freeing it.
        return Pointer(to=self._state[]).unsafe_origin_cast[
            MutUntrackedOrigin
        ]()

    def close(mut self):
        if not self._state[].active:
            return
        var p = self._ptr()
        _lock(p)
        p[].stop = True
        _notify_completion(p)
        _check(
            external_call["pthread_cond_broadcast", Int32](Pointer(to=p[].work))
        )
        _unlock(p)
        if self._feeder:
            _check(
                external_call["pthread_join", Int32](
                    self._feeder.take(), Int(0)
                )
            )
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
        # No worker can access a borrowed slot beyond this point.
        self._threads.clear()
        p[].active = False
        p[].stop = False
        p[].admitted = 0
        p[].input.count = 0
        p[].fields.count = 0
        p[].prefer_input = True
        for i in range(len(p[].jobs)):
            p[].jobs[i] = None

    def __deinit__(deinit self):
        self.close()


def _ready(p: _Handle, i: Int) -> Bool:
    if not p[].active:
        return True
    _lock(p)
    var done = not p[].jobs[i]
    _unlock(p)
    return done


def _wait(p: _Handle, i: Int, *, input: Bool = False):
    if not p[].active:
        return
    _lock(p)
    while (input and not p[].admitted) or p[].jobs[i]:
        # Only help with field jobs. Input belongs to the inflaters.
        if (
            not input
            and p[].fields.count
            and p[].fields.ids[p[].fields.head] == i
        ):
            _ = p[].fields.pop()
            _unlock(p)
            _execute(p, i)
            return
        p[].waiting = i
        _await_change(p)
        p[].waiting = -1
    _unlock(p)
