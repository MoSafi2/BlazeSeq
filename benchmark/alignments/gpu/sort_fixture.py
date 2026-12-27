"""Shuffle complete BAM records without rewriting their encoded bodies."""
import gzip
import random
import struct
import sys
from pathlib import Path
from test_inflate import member


def integer(data, p):
    return struct.unpack_from("<i", data, p)[0]


def split(data):
    if data[:4] != b"BAM\x01":
        raise ValueError("Invalid BAM magic")
    p = 8 + integer(data, 4)
    refs = integer(data, p)
    p += 4
    for _ in range(refs):
        p += 8 + integer(data, p)
    return p


def records(data):
    p = split(data)
    while p < len(data):
        end = p + 4 + integer(data, p)
        if end < p + 36 or end > len(data):
            raise ValueError("Invalid record size")
        yield data[p:end]
        p = end


def shuffle(src, dest):
    with gzip.open(src, "rb") as stream:
        data = stream.read()
    rows = list(records(data))
    random.Random(67).shuffle(rows)
    header = data[:split(data)]
    text = data[8:8+integer(data,4)]
    if not text.startswith(b"@HD") or b"SO:coordinate" not in text.splitlines()[0]:
        raise ValueError("Expected coordinate-sorted input with SO:coordinate")
    new = text.replace(b"SO:coordinate", b"SO:unsorted", 1)
    header = data[:4] + struct.pack("<i", len(new)) + new + header[8+len(text):]
    with Path(dest).open("xb") as out:
        chunk = bytearray(header)
        for row in rows:
            chunk.extend(row)
            while len(chunk) >= 65280:
                out.write(member(chunk[:65280], 1))
                del chunk[:65280]
        if chunk:
            out.write(member(chunk, 1))
        out.write(member(b""))


if __name__ == "__main__":
    shuffle(*sys.argv[1:])
