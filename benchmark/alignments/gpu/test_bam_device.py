"""Generate tricky record boundaries without external BAM dependencies."""

import csv
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

from test_inflate import member


def record(tag=b""):
    core = struct.pack("<iiBBHHHIiii", 0, 3, 2, 35, 4681, 1, 0, 5, -1, -1, 0)
    body = core + b"x\0" + struct.pack("<I", 5 << 4) + b"\x12\x48\x20" + bytes(5)
    if tag:
        body += b"ZZBC" + struct.pack("<I", len(tag)) + tag
    return struct.pack("<I", len(body)) + body


def test(cpu, gpu, root):
    bam = root / "input.bam"
    ref = root / "expected.bin"
    header = b"BAM\1" + struct.pack("<iii", 0, 1, 2) + b"r\0" + struct.pack("<i", 1000)
    # Force a false anchor inside a B:C tag. The preceding record crosses it.
    padding = 8192 - len(header) - len(record()) - 8
    for fake in (False, True):
        tag = bytes(padding) + (record() * 2 if fake else bytes(100))
        data = header + record(tag) + record() * 500
        # Split the header, a block_size word and a record body.
        cuts = [0, 7, len(header) + 2, 8111, len(data)]
        bam.write_bytes(b"".join(member(data[a:b]) for a, b in zip(cuts, cuts[1:])) + member(b""))
        subprocess.run([cpu, bam, "1", ref], check=True, stdout=subprocess.DEVNULL)
        result = subprocess.run([gpu, bam, "1", ref], check=True, text=True, capture_output=True)
        rows = list(csv.DictReader(result.stdout.splitlines()))
        assert len(rows) == 3
        assert all(int(r["rows"]) == 501 and int(r["fallback"]) == fake for r in rows)

    bam.write_bytes(member(header + record()[:-1]) + member(b""))
    bad = subprocess.run([gpu, bam, "1", ref], capture_output=True)
    assert bad.returncode == 1 and b"Invalid or empty BAM structure" in bad.stderr


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as directory:
        test(sys.argv[1], sys.argv[2], Path(directory))
