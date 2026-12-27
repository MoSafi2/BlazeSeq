"""BamReader end-to-end workloads and ordered reference outputs."""
from std.sys import argv
from std.time import perf_counter_ns
from blazeseq import BamReader
from blazeseq.io import FileWriter
from bam_workloads import reference


def run[
    task: Int
](path: String, workers: Int, mut output: List[UInt32]) raises -> Int:
    output.clear()
    var start = perf_counter_ns()
    var reader = BamReader(path, workers=workers)
    while case .some(row) = reader.next_view():
        output.append(reference[task](row))
    return Int(perf_counter_ns() - start)


def main() raises:
    var args = argv()
    if len(args) != 4:
        raise Error("path.bam trials reference.bin")
    var path = String(args[1])
    var trials = Int(String(args[2]))
    if trials < 1:
        raise Error("Invalid trials")
    var f = FileWriter(String(args[3]))
    print("task,workers,trial,rows,wall_ns")
    comptime for task in range(3):
        var expected = List[UInt32]()
        _ = run[task](path, 1, expected)
        var data = Span(
            unsafe_ptr=expected.unsafe_ptr().unsafe_bitcast[Byte](),
            length=len(expected) * 4,
        )
        var pos = 0
        while pos < len(data):
            var n = f.write_once(data[pos:])
            if not n:
                raise Error("Short write")
            pos += n
        var output = List[UInt32](capacity=len(expected))
        for trial in range(trials + 1):
            for j in range(4):
                var w = [1, 4, 8, 16][(j + trial) % 4]
                var ns = run[task](path, w, output)
                if output != expected:
                    raise Error("CPU results changed")
                if trial:
                    print(task, w, trial, len(output), ns, sep=",")
    f.close()
