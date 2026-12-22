"""Time one checked alignment filter or raw BGZF drain, excluding compilation."""

from blazeseq import BamReader, BgzfBackend, BgzfReader, FileReader
from blazeseq.io import read_into_span
from std.pathlib import Path
from std.time import perf_counter_ns
from std.sys import argv


def scan(
    path: String, kind: String, backend: BgzfBackend, workers: Int
) raises -> Int:
    var count = 0
    if kind == "bgzf":
        var reader = BgzfReader(
            FileReader(Path(path)), backend=backend, workers=workers
        )
        if reader.backend() != backend:
            raise Error("Unexpected BGZF decoder")
        var buf = List[Byte](length=65536, fill=0)
        while True:
            var got = Int(read_into_span(reader, Span(buf), len(buf)))
            if not got:
                break
            count += got
    elif kind == "bam":
        var bam = BamReader(path, backend=backend, workers=workers, strict=True)
        if bam.backend() != backend:
            raise Error("Unexpected BAM decoder")
        while case .some(row) = bam.next_view():
            if (row.flags().bits & 2308) == 0 and row.mapping_quality().or_else(
                255
            ) >= 30:
                count += 1
    else:
        raise Error("Expected bgzf or bam")
    return count


def main() raises:
    var args = argv()
    var backend = BgzfBackend.zlib
    if args[2] == "libdeflate":
        backend = BgzfBackend.libdeflate
    elif args[2] != "zlib":
        raise Error("Expected libdeflate or zlib")
    var workers = Int(args[4]) if len(args) > 4 else 1
    var start = perf_counter_ns()
    var result = scan(args[3], args[1], backend, workers)
    print(result, perf_counter_ns() - start)
