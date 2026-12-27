"""Consuming libdeflate path for contiguous, caller-owned BGZF output."""
from ._pool import _Task, _submit, _wait
from .bgzf import BgzfReader, _frame, _group_count, _LIMIT
from .bgzf_backend import _Libdeflate, _load, _LIB
from .readers import FileReader

comptime _File = BgzfReader[FileReader]
comptime _Target = Pointer[Byte, MutUntrackedOrigin]


trait _WindowSink:
    def publish(mut self, end: Int):
        ...


struct _WindowJob(_Task):
    var decoder: _Libdeflate
    var data: List[Byte]
    var frames: List[Tuple[Int, Int]]
    var dst: Optional[_Target]
    var valid: Int
    var error: Optional[Error]

    def __init__(out self) raises:
        self.decoder = _Libdeflate(_load(_LIB))
        self.frames = List[Tuple[Int, Int]](capacity=4)
        self.data = List[Byte](capacity=2 * _LIMIT)
        self.dst = None
        self.valid = 0
        self.error = None

    def run(mut self):
        var pos = 0
        self.valid = 0
        try:
            for i in range(len(self.frames)):
                var size, n = self.frames[i]
                var dst = Span(
                    unsafe_ptr=self.dst.value().unsafe_offset(self.valid),
                    length=n,
                )
                self.decoder.decode(Span(self.data)[pos : pos + size], dst, n)
                self.valid += n
                pos += size
        except err:
            self.error = err^
        self.dst = None


struct _WindowInflater(Movable):
    var jobs: List[_WindowJob]

    def __init__(out self):
        self.jobs = List[_WindowJob]()

    def start(mut self, mut src: _File) raises:
        # The reader may already have prefetched while reading the header.
        # Keep its current member and resume at the next compressed offset.
        if src._pool.active():
            src._close()
            src._stream[].input.source.seek(src._next_block)
            src._stream[].input._after_seek(src._next_block)
            src._stream[].groups.clear()
        var width = max(1, _group_count(src._workers))
        self.jobs.reserve(width)
        for _ in range(width):
            self.jobs.append(_WindowJob())
        if src._workers > 1:
            src._pool.start(src._workers)

    def read[
        o: MutOrigin
    ](
        mut self,
        mut src: _File,
        dst: Span[Byte, o],
        mut used: Int,
        mut sink: Some[_WindowSink],
    ) raises:
        if not len(self.jobs):
            self.start(src)
        var initial = used
        var width = len(self.jobs)
        var pool = src._pool._ptr()
        while used < len(dst) and not src._finished:
            if src._pos < src._end:
                var count = min(src._end - src._pos, len(dst) - used)
                dst[used : used + count].copy_from(
                    Span(src._out)[src._pos : src._pos + count]
                )
                src._pos += count
                used += count
                continue
            # Prefer whole members. If a carried record needs more bytes,
            # use the serial member buffer to guarantee forward progress.
            if len(dst) - used < _LIMIT:
                if used > initial:
                    return
                if not src._serial():
                    src._finished = True
                continue
            var head = 0
            var queued = 0
            var reserved = used
            var failure: Optional[Error] = None
            var failed = False
            while len(dst) - reserved >= _LIMIT and not src._finished:
                if queued == width:
                    _wait(pool, head)
                    queued -= 1
                    ref ready = self.jobs[head]
                    used += ready.valid
                    head = (head + 1) % width
                    if ready.error:
                        failure = ready.error.value().copy()
                        failed = True
                        break
                    sink.publish(used)
                var id = (head + queued) % width
                ref job = self.jobs[id]
                job.frames.clear()
                job.data.clear()
                var first = reserved
                # Submit complete members before reporting a later
                # compressed framing error, even within the same job.
                try:
                    while (
                        len(job.frames) < 2
                        and len(job.data) < _LIMIT
                        and len(dst) - reserved >= _LIMIT
                    ):
                        var size, n = _frame(src._stream[].input)
                        if not size:
                            src._finished = True
                            break
                        job.frames.append((size, n))
                        job.data.extend(src._stream[].input.take(size))
                        reserved += n
                        src._next_block += size
                        src._last_empty = n == 0
                except err:
                    failure = err^
                if len(job.frames):
                    job.dst = (
                        dst.unsafe_ptr()
                        .unsafe_offset(first)
                        .unsafe_origin_cast[MutUntrackedOrigin]()
                    )
                    _submit(pool, id, job, False)
                    queued += 1
                if failure:
                    break
            # Jobs borrow disjoint pinned ranges. Always join all of them
            # before DMA or unwinding, and publish only the verified prefix.
            for j in range(queued):
                var id = (head + j) % width
                _wait(pool, id)
                if not failed:
                    used += self.jobs[id].valid
                    sink.publish(used)
                    if self.jobs[id].error:
                        failed = True
                        failure = self.jobs[id].error.value().copy()
            if failure:
                raise failure.value().copy()
