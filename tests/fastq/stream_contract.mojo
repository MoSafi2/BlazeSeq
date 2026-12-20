"""Child process for the FIFO and standard stream integration checks."""

from blazeseq import FastqReader, MemoryReader, PairedFastqReader
from std.sys import argv


def main() raises:
    var args = argv()
    if len(args) == 3:
        with PairedFastqReader(
            String(args[1]), String(args[2]), threads=4
        ) as pairs:
            for a, b in pairs:
                print(a.id(), b.id())
        return

    var input = String("@ok\nA\n+\nI\nbad\nT\n+\nI\n")
    var views = FastqReader(MemoryReader(input.copy()))
    for row in views.views():
        print(row.id())
    var batches = FastqReader(MemoryReader(input^), batch_size=1)
    for batch in batches.batches():
        print(len(batch))
