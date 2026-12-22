"""Compare scalar and consuming paths with identical count and field totals."""

from std.pathlib import Path
from std.sys import argv
from blazeseq import BamReader, DecodedAlignment, FileReader
from blazeseq.io import Reader


def scan[
    R: Reader
](var reader: BamReader[R], mode: String, kind: String) raises:
    var count = 0
    var total = 0
    if kind == "batch":
        if mode == "scan":
            var stream = reader^.batches()
            while case .some(var batch) = stream.next_batch():
                count += len(batch)
        else:
            var stream = reader^.batches[decoded=True]()
            while case .some(var batch) = stream.next_batch():
                count += len(batch)
                for row in batch:
                    total += (
                        row.sequence_length()
                        + len(row.quality())
                        + len(row.cigar())
                        + len(row.tags())
                    )
    elif mode == "scan":
        while reader.next_view():
            count += 1
    else:
        var row = DecodedAlignment()
        while reader.read_into(row):
            count += 1
            total += (
                row.sequence_length()
                + len(row.quality())
                + len(row.cigar())
                + len(row.tags())
            )
    print(count, total)


def main() raises:
    var args = argv()
    if (
        len(args) != 5
        or (args[2] != "scan" and args[2] != "full")
        or (args[4] != "scalar" and args[4] != "batch")
    ):
        raise Error(
            "Usage: batches file.bam|file.raw scan|full workers scalar|batch"
        )
    var workers = Int(args[3])
    if args[1].endswith(".raw"):
        scan(
            BamReader(decoded=FileReader(Path(args[1])), workers=workers),
            args[2],
            args[4],
        )
    else:
        scan(BamReader(args[1], workers=workers), args[2], args[4])
