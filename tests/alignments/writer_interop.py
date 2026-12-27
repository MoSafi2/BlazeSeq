"""Check raw payloads, BGZF framing, headers and both kinds of index."""

import gzip
from pathlib import Path
import struct
import subprocess as sp
import tempfile

from common import BIN, ROOT, TOOLS

SAM = TOOLS / "samtools"
EOF_MARK = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


def records(data):
    pos = 8 + struct.unpack_from("<I", data, 4)[0]
    count = struct.unpack_from("<I", data, pos)[0]
    pos += 4
    for _ in range(count):
        pos += 8 + struct.unpack_from("<I", data, pos)[0]
    return data[pos:]


def decode(path):
    data = path.read_bytes()
    assert data.endswith(EOF_MARK) and data.count(EOF_MARK) == 1
    pos = 0
    while pos < len(data):
        assert data[pos + 12 : pos + 16] == b"BC\x02\x00"
        pos += struct.unpack_from("<H", data, pos + 16)[0] + 1
    assert pos == len(data)
    return gzip.decompress(data)


def view(path, *args):
    return sp.check_output([SAM, "view", "--no-PG", path, *args])


def main():
    src = BIN / "data/synthetic.bam"
    raw = records(gzip.decompress(src.read_bytes()))
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        sp.run(
            [
                "mojo",
                "run",
                "--Werror",
                "-I",
                ".",
                ROOT / "writer_interop.mojo",
                tmp,
                src,
            ],
            check=True,
        )
        assert not records(decode(root / "empty.bam"))
        state = 17
        data = bytearray()
        for _ in range(600000):
            state = (1664525 * state + 1013904223) & 0xFFFFFFFF
            data.append(state >> 24)
        for level in (0, 6, 12):
            assert decode(root / str(level)) == data
        for suffix in ("bai", "csi"):
            path = root / f"{suffix}.bam"
            assert records(decode(path)) == raw
            assert view(path, "-H") == view(src, "-H")
            for index in (f"{path}.{suffix}", f"{path}.second.{suffix}"):
                for region in (
                    "ref:1-1",
                    "ref:16380-16390",
                    "ref:50000-50100",
                    "ref:100001-100020",
                ):
                    assert view(path, "-X", index, region) == view(src, region)
        for suffix in ("gz", "bgz"):
            path = root / f"copy.sam.{suffix}"
            decode(path)
            assert view(path) == view(src)
            assert view(path, "-H") == view(src, "-H")
    print("BGZF, raw BAM payloads, compressed SAM, BAI and CSI region checks passed")


if __name__ == "__main__":
    main()
