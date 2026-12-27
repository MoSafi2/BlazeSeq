"""BGZF-only measurements from resident, contiguous uncompressed bytes."""
from std.sys import argv
from std.time import perf_counter_ns
from blazeseq.io import FileReader
from blazeseq.io.writers import FileWriter, _complete
from blazeseq.io.bgzf_writer import BgzfEncoder
from gpu_bgzf import BgzfEncoder as DeviceEncoder


def main() raises:
    var args = argv()
    var source = FileReader(String(args[1]))
    var data = source.read_bytes()
    var path = String(args[2])
    var backend = String(args[3])
    var width = Int(String(args[4]))
    var level = Int(String(args[5]))
    var trials = Int(String(args[6]))
    for trial in range(trials + 1):
        var total = 0
        var begin = perf_counter_ns()
        var ready: Int
        if backend == "cpu":
            var cpu = BgzfEncoder(FileWriter(path), workers=width, level=level)
            ready = perf_counter_ns()
            _complete(cpu, data[:], total)
            cpu.close()
        else:
            var gpu = DeviceEncoder(FileWriter(path), workers=width, level=level)
            ready = perf_counter_ns()
            _complete(gpu, data[:], total)
            gpu.close()
        var end = perf_counter_ns()
        print(trial, total, ready - begin, end - ready, sep=",")
