"""Compare emitted records to an independent streaming BAM selection."""

import gzip
from pathlib import Path
import struct
import sys


def number(data, pos=0):
    return struct.unpack_from("<I", data, pos)[0]


def records(path):
    with gzip.open(path, "rb") as stream:
        if stream.read(4) != b"BAM\x01":
            raise ValueError(f"{path} missing BAM magic")
        stream.read(number(stream.read(4)))
        for _ in range(number(stream.read(4))):
            stream.read(number(stream.read(4)) + 4)
        while length := stream.read(4):
            body = stream.read(number(length))
            if len(body) != number(length):
                raise ValueError(f"{path} truncated BAM")
            yield body


GC = bytes(int(x >> 4 in (2, 4)) + int(x & 15 in (2, 4)) for x in range(256))


def keep(body):
    n = number(body, 16)
    start = 32 + body[8] + 4 * (number(body, 12) & 65535)
    gc = sum(body[start : start + n // 2].translate(GC))
    if n & 1:
        gc += (body[start + n // 2] >> 4) in (2, 4)
    return n > 0 and 2 * gc >= n


def verify(source, prefix):
    full = records(prefix + "01.bam")
    filtered = records(prefix + "11.bam")
    selected = 0
    total = 0
    for row in records(source):
        if next(full, None) != row:
            raise ValueError(f"rewrite mismatch at record {total}")
        if keep(row):
            if next(filtered, None) != row:
                raise ValueError(f"selection mismatch at record {total}")
            selected += 1
        total += 1
    if next(full, None) is not None or next(filtered, None) is not None:
        raise ValueError("unexpected extra records")
    print(Path(source).name, total, "records verified,", selected, "selected")


if __name__ == "__main__":
    verify(sys.argv[1], sys.argv[2])
