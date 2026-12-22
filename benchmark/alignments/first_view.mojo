"""Warm open through the first checked view. Discard the first iteration."""

from blazeseq import BamReader, SamReader
from std.time import perf_counter_ns
from std.sys import argv


def main() raises:
    var path = argv()[1]
    var bam = path.endswith(".bam")
    for _ in range(32):
        var start = perf_counter_ns()
        if bam:
            var reader = BamReader(path, strict=True)
            var row = reader.next_view().value()
            print(perf_counter_ns() - start, row.sequence_length())
        else:
            var reader = SamReader(path, strict=True)
            var row = reader.next_view().value()
            print(perf_counter_ns() - start, row.sequence_length())
