"""Time the existing BGZF reader from memory and cached files."""
from std.pathlib import Path
from std.sys import argv
from std.time import perf_counter_ns
from blazeseq.io import (
    BgzfReader,
    FileReader,
    MemoryReader,
    Reader,
    read_into_span,
)


def drain(mut source: Some[Reader], mut buf: List[Byte]) raises -> Int:
    var total = 0
    while True:
        var n = Int(read_into_span(source, Span(buf), len(buf)))
        if not n:
            return total
        total += n


def main() raises:
    var args = argv()
    if len(args) != 3:
        raise Error("path.bam trials")
    var path = Path(String(args[1]))
    var trials = Int(String(args[2]))
    var f = FileReader(path)
    var data = f.read_bytes()
    var buf = List[Byte](length=1048576, fill=0)
    var expected = 0
    print("input,workers,trial,decoded_bytes,wall_ns")
    for trial in range(trials + 1):
        for workers in [1, 4, 8, 16]:
            for cached in [False, True]:
                var start = perf_counter_ns()
                var n: Int
                if cached:
                    var source = BgzfReader(FileReader(path), workers=workers)
                    n = drain(source, buf)
                else:
                    var memory = MemoryReader(data[:])
                    start = perf_counter_ns()
                    var source = BgzfReader(memory^, workers=workers)
                    n = drain(source, buf)
                var elapsed = perf_counter_ns() - start
                if not expected:
                    expected = n
                if n != expected or not n:
                    raise Error("Unexpected decoded length")
                if trial:
                    print(
                        "file" if cached else "memory",
                        workers,
                        trial,
                        n,
                        elapsed,
                        sep=",",
                    )
