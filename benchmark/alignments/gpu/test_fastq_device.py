"""Check within-record orientation, omitted alignments and boundary handling."""

import struct
import subprocess
import sys
import tempfile
from pathlib import Path

from test_inflate import member


def read(name, flags, missing=False):
    packed = bytes.fromhex("123456789abcdef0")
    scores = bytes([255] * 15) if missing else bytes(range(15))
    core = struct.pack("<iiBBHHHIiii", 0, 3, len(name)+1, 35, 4681, 1, flags, 15, -1, -1, 0)
    body = core + name + b"\0" + struct.pack("<I", 15 << 4) + packed + scores
    return struct.pack("<I", len(body)) + body


def run(executable, root):
    header = b"BAM\1" + struct.pack("<iii", 0, 1, 2) + b"r\0" + struct.pack("<i", 1000)
    group = (read(b"one", 0) + read(b"two", 16) + read(b"secondary", 256) +
             read(b"supplementary", 2048) + read(b"missing", 0, True))
    seq = b"ACMGRSVTWYHKDBN"
    reverse = b"NVHMDRWABSYCKGT"
    scores = bytes(range(33, 48))
    expected = (b"@one\n" + seq + b"\n+\n" + scores + b"\n@two\n" + reverse +
                b"\n+\n" + scores[::-1] + b"\n@missing\n" + seq + b'\n+\n' + b'"'*15 + b"\n")
    data = header + group * 600
    path = root / "input.bam"
    path.write_bytes(b"".join(member(data[i:i+62003]) for i in range(0, len(data), 62003))
                     + member(b""))
    subprocess.run([executable, path, root / "out", "1", "64"], check=True,
                   stdout=subprocess.DEVNULL)
    for mode in ("cpu", "gpu"):
        assert (root / f"out.{mode}.fq").read_bytes() == expected * 600


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as directory:
        run(sys.argv[1], Path(directory))
