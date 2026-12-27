"""Check BAM record content, coordinate order and equality within coordinate ties."""
import gzip
import struct
import sys
from collections import Counter
from pathlib import Path
from sort_fixture import integer, records, split


def key(row):
    ref, pos = struct.unpack_from("<Ii", row, 4)
    return ref, pos if ref != 0xffffffff else -1


def read(path):
    with gzip.open(path, "rb") as stream:
        data = stream.read()
    end = 8 + integer(data, 4)
    header = data[8:end].splitlines()[0].split(b"\t")
    return header, data[end:split(data)], list(records(data))


def check(src, outputs):
    _, dictionary, original = read(src)
    if not any(key(x) > key(y) for x, y in zip(original, original[1:])):
        raise ValueError("Input was already sorted")
    counts = Counter(original)
    del original
    reference = None
    for path in outputs:
        header, refs, rows = read(path)
        if refs != dictionary:
            raise ValueError(f"{path} changed reference dictionary")
        if b"SO:coordinate" not in header:
            raise ValueError(f"{path} missing coordinate sort order in @HD")
        if any(key(x) > key(y) for x, y in zip(rows, rows[1:])):
            raise ValueError(f"{path} not coordinate sorted")
        if not Path(str(path)+".bai").stat().st_size:
            raise ValueError("Empty BAI")
        if reference is None:
            reference = rows
        else:
            print(path, "positions differing from first output within ties",
                  sum(x != y for x, y in zip(reference, rows)))
        left = counts.copy()
        left.subtract(rows)
        print(path, len(rows), "records, changed or absent", sum((+left).values()),
              "extra", sum((-left).values()))
        if +left or -left:
            raise ValueError("BAM record bytes differ")


if __name__ == "__main__":
    check(sys.argv[1], sys.argv[2:])
