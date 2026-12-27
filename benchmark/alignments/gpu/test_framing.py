"""Boundary and failure probes for the standalone Mojo device framer."""

import csv
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

from test_bam_device import record
from test_inflate import member


def run(exe, root, exact=False):
    path = root / "probe.bam"
    cmd = [exe, path, "0", "64", "2"]
    head = b"BAM\x01" + struct.pack("<iii", 0, 1, 2) + b"r\0" + struct.pack("<i", 1000)
    eof = member(b"")

    def check(payload, count):
        path.write_bytes(payload)
        out = subprocess.run(cmd, check=True, capture_output=True, text=True)
        rows = list(csv.DictReader(out.stdout.splitlines()))
        assert len(rows) == 1 and int(rows[0]["records"]) == count, rows
        return rows[0]

    def reject(payload, message):
        path.write_bytes(payload)
        out = subprocess.run(cmd, capture_output=True)
        assert out.returncode != 0 and message in out.stderr, out.stderr

    check(member(head) + eof, 0)
    # Force a false anchor at the start of tile 1, inside a B:C field.
    fake = record(bytes(8192 - len(record()) - 8) + record() * 2)
    row = check(member(head + fake + record() * 400) + eof, 401)
    assert int(row["retries"]) == (0 if exact else 1)
    # Record-like payloads with impossible names or mate IDs should not
    # trigger the expensive exact walk. Keep the true record after the probe.
    for field in ("name", "mate"):
        decoy = bytearray(record())
        if field == "name":
            decoy[36] = 0
        else:
            struct.pack_into("<i", decoy, 24, 42)
        payload = bytes(8192 - len(record()) - 8) + decoy * 2 + bytes(512)
        row = check(member(head + record(payload) + record() * 400) + eof, 401)
        assert int(row["retries"]) == 0
    # Header larger than a window, followed by a split record length and body.
    comment = b"@CO\t" + b"x" * 80000 + b"\n"
    header = head[:4] + struct.pack("<I", len(comment)) + comment + head[8:]
    for cut in (1, 2, 3, 4, 17, 49):
        parts = [
            header[:60000],
            header[60000:] + record()[:cut],
            record()[cut:] + record() * 1150,
        ]
        row = check(b"".join(map(member, parts)) + eof, 1151)
        assert int(row["carries"]) == 1
    # Complete a large record spanning a window boundary and many tiles.
    long_row = record(bytes(64000))
    check(
        member(head + long_row[:4000]) + member(long_row[4000:] + record() * 100) + eof,
        101,
    )
    reject(member(head + record()[:-1]) + eof, b"Truncated BAM stream")
    reject(member(head + record() + b"\0\0") + eof, b"Truncated BAM stream")
    for bad in (0, 31, 0x80000000, 0xFFFFFFFF):
        reject(member(head + struct.pack("<I", bad)) + eof, b"Invalid BAM layout")
    corrupt = bytearray(record())
    struct.pack_into("<I", corrupt, 20, 100000)
    reject(member(head + corrupt) + eof, b"Invalid BAM layout")
    payload = member(head + record() * 1100)
    crc = bytearray(member(record() * 1100))
    crc[-8] ^= 1
    reject(payload + crc + eof, b"BGZF decode failed")
    reject(payload + eof[:-1], b"Truncated BGZF")
    # This prototype has an explicit one-window limit for incomplete rows.
    large = head + record(bytes(140000))
    reject(
        b"".join(member(large[i : i + 60000]) for i in range(0, len(large), 60000))
        + eof,
        b"Partial record exceeds carry capacity",
    )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        run(sys.argv[1], Path(tmp), exact="--exact" in sys.argv[2:])
