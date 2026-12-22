"""Time checked decoding on a retained sample, excluding BGZF and input I/O."""

from blazeseq import BamReader
from blazeseq.bam.decode import decode
from std.time import perf_counter_ns
from std.sys import argv


def main() raises:
    var reader = BamReader(argv()[1])
    var buffer = List[Byte]()
    var offsets = List[Int]()
    offsets.append(0)
    # Copy complete validated bodies once. Their slices remain relative to
    # each record, just as they are for the reader's input buffer.
    for _ in range(500000):
        var next = reader.next_view()
        if not next:
            break
        next.value().validate()
        buffer.extend(next.value()._data)
        offsets.append(len(buffer))
    var data = Span(buffer)
    for _ in range(7):
        var start = perf_counter_ns()
        var hits = 0
        for i in range(len(offsets) - 1):
            var layout = decode[True](
                data[offsets[i] : offsets[i + 1]], reader.header()
            )
            if (layout.core.flags.bits & 2308) == 0 and layout.core.mapq >= 30:
                hits += 1
        print(len(offsets) - 1, hits, perf_counter_ns() - start)
