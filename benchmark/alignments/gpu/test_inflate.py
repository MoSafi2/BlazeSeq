"""Exercise canonical BGZF edge cases and verify preflight rejects corruption."""

import csv
import random
import struct
import subprocess
import sys
import tempfile
import zlib
from pathlib import Path


def member(data, level=6):
    payload = zlib.compress(data, level, wbits=-15)
    header = bytes.fromhex("1f8b08040000000000ff060042430200")
    return (header + struct.pack("<H", len(payload) + 25) + payload
            + struct.pack("<II", zlib.crc32(data), len(data)))


def main(executable, path):
    rng = random.Random(67)
    chunks = [rng.randbytes(n) for n in (1, 2, 127, 128, 129, 255, 256, 257, 65000)]
    chunks += [b"x" * 65536, b""] + [rng.randbytes(71) for _ in range(55)]
    valid = b"".join(member(data, i % 10) for i, data in enumerate(chunks)) + member(b"")
    path.write_bytes(valid)
    cmd = [executable, str(path), "1"]
    result = subprocess.run(cmd, check=True, capture_output=True, text=True)
    rows = list(csv.DictReader(result.stdout.splitlines()))
    assert len(rows) == 24
    assert all(int(r["decoded_bytes"]) == sum(map(len, chunks)) for r in rows)
    assert all(int(r["blocks"]) == 65 for r in rows)

    # Arrange a header split five bytes into the next member, followed by
    # a batch that hits the 1,024-block limit with bytes already on device.
    full = member(bytes(64000), 0)
    count, leftover = divmod((8 << 20) - 5, len(full))
    prefix = full * count + member(bytes(leftover - len(member(b"", 0))), 0)
    assert len(prefix) == (8 << 20) - 5
    path.write_bytes(prefix + member(b"z") * 1025 + member(b""))
    direct = subprocess.run(cmd + ["--compare"], check=True, capture_output=True, text=True)
    records = list(csv.DictReader(direct.stdout.splitlines()))
    assert len(records) == 40
    assert all(int(r["blocks"]) == count + 1 + 1025 for r in records)
    assert all(int(r["batches"]) == 3 for r in records if r["prep"] in ("gpu8", "host8"))

    bad = member(b"hello")
    for pos in (0, 12, 16, 18, -8, -4):
        corrupt = bytearray(bad)
        corrupt[pos] ^= 0x80
        path.write_bytes(corrupt)
        result = subprocess.run(cmd, capture_output=True)
        assert result.returncode == 1 and not result.stdout, (pos, result)
    path.write_bytes(bad[:-1])
    result = subprocess.run(cmd, capture_output=True)
    assert result.returncode == 1 and b"BSIZE" in result.stderr


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as folder:
        main(sys.argv[1], Path(folder) / "fixture.bgz")
