"""Verify matching FASTQ categories and mate association, allowing reordered pairs."""
import gzip
import sys
from collections import Counter
from itertools import zip_longest
from pathlib import Path


def records(path):
    if not path.exists():
        return
    with gzip.open(path, "rb") as stream:
        for name in stream:
            seq, plus, quality = stream.readline(), stream.readline(), stream.readline()
            if not name.startswith(b"@") or not plus.startswith(b"+") or not quality or len(seq) != len(quality):
                raise ValueError(f"Malformed FASTQ in {path.name}")
            yield name, seq, quality


def pairs(prefix):
    a = records(Path(prefix + "_1.fastq.gz"))
    b = records(Path(prefix + "_2.fastq.gz"))
    for left, right in zip_longest(a, b):
        if (not left or not right or not left[0].endswith(b"/1\n")
                or not right[0].endswith(b"/2\n") or left[0][:-3] != right[0][:-3]):
            raise ValueError("Invalid pair association")
        yield left, right


def compare(label, left, right):
    counts = Counter(left)
    total = sum(counts.values())
    extra = 0
    for row in right:
        if counts[row]:
            counts[row] -= 1
        else:
            extra += 1
    missing = sum(counts.values())
    print(label, "matched", total - missing, "missing", missing, "extra", extra)
    return total, not (missing or extra)


def validate(first, second):
    n, ok = compare("pairs", pairs(first), pairs(second))
    reads = 2 * n
    for suffix in ("_o1.fq.gz", "_o2.fq.gz", "_single.fq.gz"):
        n, equal = compare(suffix, records(Path(first+suffix)), records(Path(second+suffix)))
        reads += n
        ok &= equal
    if not reads or not ok:
        raise ValueError("Empty or different FASTQ outputs")
    print(reads, "reads verified")


if __name__ == "__main__":
    validate(sys.argv[1], sys.argv[2])
