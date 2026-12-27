"""Small-window carry, exact fallback and checked BGZF failure cases."""
import csv
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

from test_bam_device import record
from test_inflate import member


def run(cpu, hybrid, directory):
    bam = directory / "boundary.bam"
    ref = directory / "expected.bin"
    header = b"BAM\1" + struct.pack("<iii", 0, 1, 2) + b"r\0" + struct.pack("<i", 1000)
    # Split the binary header, then split a length word after two bytes.
    # A tag contains two apparent records exactly on an 8 KiB tile.
    comment = b"@CO\t" + b"x" * 59000 + b"\n"
    header = header[:4] + struct.pack("<I", len(comment)) + comment + header[8:]
    pad = 65536 - len(header) - len(record()) - 8
    first = record(bytes(pad) + 2 * record())
    data = header + first + record() * 6000
    cuts = [0, 32768, len(header) + len(first) + 2]
    cuts += list(range(cuts[-1] + 65535, len(data), 65535)) + [len(data)]
    valid = b"".join(member(data[a:b]) for a, b in zip(cuts, cuts[1:])) + member(b"")
    bam.write_bytes(valid)
    subprocess.run([cpu, bam, "1", ref], check=True, stdout=subprocess.DEVNULL)
    cmd = [hybrid, bam, "1", ref, "64"]
    result = subprocess.run(cmd, check=True, capture_output=True, text=True)
    rows = list(csv.DictReader(result.stdout.splitlines()))
    assert len(rows) == 28
    assert all(int(r["decoded_bytes"]) == len(data) for r in rows)
    parsed = [r for r in rows if int(r["mode"]) >= 4]
    assert all(int(r["rows"]) == 6001 and int(r["carry_windows"]) >= 3 for r in parsed)

    assert all(int(r["fallbacks"]) >= 1 for r in parsed)

    def rejected(payload, message):
        bam.write_bytes(payload)
        bad = subprocess.run(cmd, capture_output=True)
        assert bad.returncode != 0 and message in bad.stderr, bad.stderr

    corrupt = bytearray(valid)
    corrupt[-36] ^= 1
    rejected(corrupt, b"BGZF decode failed")
    rejected(valid[:-1], b"Truncated BGZF")
    rejected(member(header + record()[:-1]), b"Truncated BAM stream")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        run(sys.argv[1], sys.argv[2], Path(tmp))
