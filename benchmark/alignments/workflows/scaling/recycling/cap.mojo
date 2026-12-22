from blazeseq import BamReader
from std.sys import argv


def main() raises:
    var stream = BamReader(argv()[1], workers=8).batches()
    var total = 0
    var oversized = 0
    var peak_capacity = 0
    var observed = 0
    var rows = 0
    while case .some(var b) = stream.next_batch():
        var cap = b._window[].storage.data.capacity()
        peak_capacity = max(cap, peak_capacity)
        oversized += Int(cap > 65537)
        total += cap
        observed += 1
        rows += len(b)
    print(rows, observed, oversized, peak_capacity, total // observed)
