"""Feed checked BGZF groups into disjoint ranges of reusable pinned windows."""
from std.ffi import external_call
from std.pathlib import Path
from std.sys import argv
from std.time import perf_counter_ns
from blazeseq.io import BufferedReader, FileReader
from blazeseq.io.bgzf import _frame
from blazeseq.io.bgzf_backend import _Libdeflate, _load
from blazeseq.io._pool import _Pool, _Task, _submit, _wait

comptime Target = Pointer[Byte, MutUntrackedOrigin]


struct Job(_Task):
    var decoder: _Libdeflate
    var data: List[Byte]
    var frames: List[Tuple[Int, Int]]
    var dst: Target
    var failed: Bool

    def __init__(out self, dst: Target) raises:
        self.decoder = _Libdeflate(_load("libdeflate.so.0"))
        self.data = List[Byte](capacity=131072)
        self.frames = List[Tuple[Int, Int]](capacity=8)
        self.dst = dst
        self.failed = False

    def run(mut self):
        var pos = 0
        var output = 0
        try:
            for i in range(len(self.frames)):
                var size, n = self.frames[i]
                # libdeflate consumes the gzip trailer, checking CRC and ISIZE.
                var dest = Span(
                    unsafe_ptr=self.dst.unsafe_offset(output), length=n
                )
                self.decoder.decode(self.data[pos : pos + size], dest, n)
                output += n
                pos += size
        except:
            self.failed = True


trait WindowObserver:
    def observe(mut self, data: Span[Byte, _]) raises:
        ...


struct IgnoreWindow(WindowObserver):
    def __init__(out self):
        pass

    def observe(mut self, data: Span[Byte, _]) raises:
        pass


def produce(
    path: String, workers: Int, capacity: Int
) raises -> Tuple[Int, Int, Int]:
    var ignore = IgnoreWindow()
    return produce_observed(path, workers, capacity, ignore)


def produce_observed(
    path: String, workers: Int, capacity: Int, mut observer: Some[WindowObserver]
) raises -> Tuple[Int, Int, Int]:
    var src = BufferedReader(FileReader(Path(path)), 524288)
    var width = workers * 3
    var jobs = List[Job](capacity=width)
    for _ in range(width):
        jobs.append(Job(external_call["target", Target, Int](0)))
    # Stable job storage and pinned windows outlive every pool access.
    var pool = _Pool(width, workers)
    var total = 0
    var batches = 0
    var ns = 0
    var eof = False
    try:
        while not eof:
            var dst = external_call["target", Target, Int](batches % 2)
            var start = perf_counter_ns()
            var used = 0
            var count = 0
            var full = False
            while not full and not eof:
                var j = count % width
                if count >= width:
                    _wait(pool._ptr(), j)
                    if jobs[j].failed:
                        raise Error("BGZF decode failed")
                ref job = jobs[j]
                job.dst = dst.unsafe_offset(used)
                job.frames.clear()
                job.data.clear()
                while len(job.frames) < 4 and len(job.data) < 65536:
                    var size, n = _frame(src)
                    if not size:
                        eof = True
                        break
                    if used + n > capacity:
                        full = True
                        break
                    job.frames.append((size, n))
                    job.data.extend(src.take(size))
                    used += n
                if len(job.frames):
                    _submit(pool._ptr(), j, job, False)
                    count += 1
            for j in range(min(count, width)):
                _wait(pool._ptr(), j)
                if jobs[j].failed:
                    raise Error("BGZF decode failed")
            ns += Int(perf_counter_ns() - start)
            if used:
                if (
                    external_call["submit_window", Int, Int, Int](
                        batches % 2, used
                    )
                    != 0
                ):
                    raise Error("GPU submission failed")
                observer.observe(Span(unsafe_ptr=dst, length=used))
                batches += 1
                total += used
    except e:
        pool.close()
        raise e^
    pool.close()
    if external_call["drain_windows", Int]() != 0:
        raise Error("Failed to finish stream")
    return total, batches, ns


def main() raises:
    var args = argv()
    if len(args) != 5 and len(args) != 6:
        raise Error("input.bam trials reference.bin window_KiB [workers]")
    var trials = Int(String(args[2]))
    var only = Int(String(args[5])) if len(args) == 6 else 0
    if only < 0 or only > 64:
        raise Error("Invalid workers")
    var capacity = Int(String(args[4])) * 1024
    if capacity < 65536 or capacity > 64 * 1024 * 1024 or trials < 1:
        raise Error("Expected 64..65536 KiB and positive trials")
    var path = String(args[1])
    var file = FileReader(Path(String(args[3])))
    var reference = file.read_bytes()
    var setup = perf_counter_ns()
    if (
        external_call["allocate_windows", Int, Int, Int](
            capacity, len(reference)
        )
        != 0
    ):
        raise Error("Cannot allocate pipeline")
    var setup_ns = perf_counter_ns() - setup
    print(
        "workers,mode,window_bytes,trial,decoded_bytes,batches,wall_ns,producer_ns,rows,carry_windows,fallbacks,setup_ns"
    )
    try:
        for trial in range(trials + 1):
            for i in range(1 if only else 4):
                var w = only if only else [1, 4, 8, 16][(i + trial) % 4]
                for j in range(7):
                    var mode = (j + trial) % 7
                    external_call["begin_windows", NoneType, Int](
                        mode + (0 if trial else 7)
                    )
                    var start = perf_counter_ns()
                    var total, batches, ns = produce(path, w, capacity)
                    var elapsed = perf_counter_ns() - start
                    var rows = external_call[
                        "verify_windows",
                        Int,
                        type_of(reference.unsafe_ptr()),
                        Int,
                    ](reference.unsafe_ptr(), len(reference))
                    if rows < 0:
                        raise Error("Incorrect output")
                    if trial:
                        print(
                            w,
                            mode,
                            capacity,
                            trial,
                            total,
                            batches,
                            elapsed,
                            ns,
                            rows,
                            external_call["carry_count", Int](),
                            external_call["fallback_count", Int](),
                            setup_ns,
                            sep=",",
                        )
    except e:
        external_call["release_windows", NoneType]()
        raise e^
    external_call["release_windows", NoneType]()
