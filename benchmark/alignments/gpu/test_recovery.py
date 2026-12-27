"""Inject valid record-like data into auxiliary arrays without changing framing."""

import csv
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

from test_bam_device import record
from test_inflate import member

HEADER = b"BAM\x01" + struct.pack("<iii", 0, 1, 2) + b"r\0" + struct.pack("<i", 1000)
TILE = 8192
SIZE = 4 * TILE
BASE = len(record()) + 8
SHORT = record(bytes(256 - BASE))


def decoys(where):
    payload = bytearray(SIZE - BASE)
    fake = record() * 2
    for pos in where:
        payload[pos - BASE : pos - BASE + len(fake)] = fake
    return record(payload)


def cases(exe, root):
    path = root / "input.bam"

    def check(parts, rows, repairs, carries=0):
        path.write_bytes(b"".join(member(x) for x in parts) + member(b""))
        cmd = [exe, path, "0", "64", "2"]
        result = subprocess.run(cmd, capture_output=True, text=True, check=True)
        (data,) = csv.DictReader(result.stdout.splitlines())
        assert (int(data["records"]), int(data["retries"]), int(data["carries"])) == (
            rows,
            repairs,
            carries,
        ), data

    normal = SHORT * 128
    triple = decoys([TILE, 2 * TILE, 3 * TILE])
    # Successive invalid anchors before the next reachable segment.
    check([HEADER + triple + normal[:-256]], 128, 1)
    # A true anchor followed by a second, independent false run.
    single = decoys([TILE])
    check([HEADER, single + single], 2, 1)
    # An entire apparent record stream fills the last part of a tag.
    fake_tail = record(bytes(TILE - BASE) + normal[: 3 * TILE])
    check([HEADER + fake_tail], 1, 1)
    # Reject every guess inside a record that continues in another window.
    check([HEADER + normal + triple[:-256], triple[-256:] + normal], 257, 2, 1)
    # A bogus split must not conceal a malformed record later in the chain.
    path.write_bytes(member(HEADER + triple + normal[:TILE] + bytes(4)) + member(b""))
    bad = subprocess.run([exe, path, "0", "64", "2"], capture_output=True)
    assert bad.returncode != 0 and b"Invalid BAM layout" in bad.stderr, bad.stderr


def stress(path, frequency):
    # Four 32 MiB windows. Put a long record in every 32 KiB unit at
    # identical positions for both inputs. Only the tag contents change.
    plain = member(decoys([]))
    bad = member(decoys([TILE, 2 * TILE, 3 * TILE]))
    normal = member(SHORT * 128)
    with path.open("wb") as stream:
        stream.write(member(HEADER))
        for i in range(4095):
            if i % 64:
                stream.write(normal)
            elif frequency and i % frequency == 0:
                stream.write(bad)
            else:
                stream.write(plain)
        stream.write(member(b""))


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        cases(sys.argv[1], Path(tmp))
    if len(sys.argv) > 2:
        for name, freq in (("clean", 0), ("sparse", 1024), ("many", 64)):
            stress(Path(sys.argv[2]) / (name + ".bam"), freq)
