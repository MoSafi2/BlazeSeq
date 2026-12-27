"""Repack the same validated BAM prefix under three BGZF boundary policies."""

import argparse
import gzip
import random
import struct
from contextlib import ExitStack
from pathlib import Path

from test_inflate import member

LIMIT = 65280


def take(src, n):
    data = src.read(n)
    if len(data) != n:
        raise ValueError("Truncated input")
    return data


def word(src):
    return struct.unpack("<I", take(src, 4))[0]


def chunks(src, count):
    if take(src, 4) != b"BAM\1":
        raise ValueError("Not a BAM")
    src.seek(word(src), 1)
    for _ in range(word(src)):
        src.seek(word(src) + 4, 1)
    size = src.tell()
    src.seek(0)
    yield take(src, size)
    for _ in range(count):
        raw = take(src, 4)
        yield raw + take(src, struct.unpack("<I", raw)[0])


def generate(path, count, root):
    root.mkdir(exist_ok=True, parents=True)
    rng = random.Random(67)
    with gzip.open(path, "rb") as src, ExitStack() as stack:
        targets = [
            stack.enter_context((root / (name + ".bam")).open("xb"))
            for name in ("packed", "fixed", "random")
        ]
        buffers = [bytearray() for _ in targets]
        sizes = [LIMIT, LIMIT, rng.randint(32768, LIMIT)]
        for row in chunks(src, count):
            if buffers[0] and len(buffers[0]) + len(row) > LIMIT:
                targets[0].write(member(buffers[0], 1))
                buffers[0].clear()
            for i, buf in enumerate(buffers):
                buf.extend(row)
                while len(buf) >= sizes[i]:
                    targets[i].write(member(buf[: sizes[i]], 1))
                    del buf[: sizes[i]]
                    if i == 2:
                        sizes[i] = rng.randint(32768, LIMIT)
        for out, buf in zip(targets, buffers):
            if buf:
                out.write(member(buf, 1))
            out.write(member(b""))
    # Check every decoded byte, including the header and auxiliary fields.
    with ExitStack() as stack:
        streams = [stack.enter_context(gzip.open(t.name, "rb")) for t in targets]
        while True:
            data = streams[0].read(1 << 20)
            if any(s.read(1 << 20) != data for s in streams[1:]):
                raise ValueError("Reblocked streams differ")
            if not data:
                break


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("count", type=int)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    generate(args.input, args.count, args.out)
