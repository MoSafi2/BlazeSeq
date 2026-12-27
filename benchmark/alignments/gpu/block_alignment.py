"""Measure BGZF start alignment on known, validated canonical BAM fixtures."""

import struct
import sys
import zlib


def word(buf, pos):
    return struct.unpack_from("<I", buf, pos)[0]


def profile(path):
    blocks = aligned = near = rows = 0
    prefix = b""
    skip = 0
    data = b""
    header = True
    with open(path, "rb") as stream:
        while h := stream.read(18):
            if h[12:16] != b"BC\x02\0":
                raise ValueError("Expected canonical BGZF")
            size = int.from_bytes(h[16:18], "little") + 1
            chunk = zlib.decompress(h + stream.read(size - 18), 31)
            if not chunk:
                continue
            if header:
                data += chunk
                if len(data) < 12:
                    continue
                pos = 12 + word(data, 4)
                if pos > len(data):
                    continue
                for _ in range(word(data, pos - 4)):
                    if pos + 4 > len(data):
                        pos = len(data) + 1
                        break
                    pos += 8 + word(data, pos)
                if pos > len(data):
                    continue
                header = False
                chunk = data[pos:]
                if not chunk:
                    continue
                # A member containing header bytes is not a candidate.
            else:
                blocks += 1
                aligned += not prefix and not skip
                if not prefix:
                    near += skip < min(512, len(chunk))
                elif len(prefix) + len(chunk) >= 4:
                    near += 4 + word(prefix + chunk[:4], 0) - len(prefix) < min(
                        512, len(chunk)
                    )
            if prefix:
                chunk = prefix + chunk
                prefix = b""
            pos = skip
            while pos + 4 <= len(chunk):
                length = word(chunk, pos)
                if length < 32:
                    raise ValueError("Invalid record")
                pos += length + 4
                rows += 1
            prefix = chunk[pos:]
            skip = max(0, pos - len(chunk))
    if prefix or skip or header:
        raise ValueError("Truncated input")
    print(rows, blocks, aligned, near, sep=",")


if __name__ == "__main__":
    print("records,members,exact,within_512")
    for arg in sys.argv[1:]:
        profile(arg)
