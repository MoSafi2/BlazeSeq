"""Scan a single unwrapped sequence with a fixed input buffer."""
from std.sys import argv
from std.time import perf_counter_ns
from blazeseq import FastaReader


def memory() raises:
    var status = open("/proc/self/status", "r")
    for line in status.read().split("\n"):
        if line.startswith("VmRSS") or line.startswith("VmHWM"):
            print(line)
    status^.close()


def main() raises:
    var r = FastaReader(String(argv()[1]), capacity=65536, max_capacity=65536)
    if not r.next_header():
        raise Error("Missing header")
    memory()
    var total = 0
    var largest = 0
    var start = perf_counter_ns()
    while case .some(chunk) = r.next_chunk():
        total += len(chunk)
        largest = max(largest, len(chunk))
    print(total, largest, perf_counter_ns() - start)
    memory()
    if largest > 65536 or total != Int(String(argv()[2])) or r.next_header():
        raise Error("Invalid chunk or sequence length")
