"""Cross-check BGZF hints against the fixed-tile walk on identical BAM bytes."""

import csv
from pathlib import Path
import struct
import subprocess
import sys
import tempfile

from test_bam_device import record
from test_inflate import member


def run(exe, root):
    header = (
        b"BAM\x01" + struct.pack("<iii", 0, 1, 2) + b"r\0" + struct.pack("<i", 1000)
    )
    path = root / "input.bam"

    def check(parts, count, trials=0):
        path.write_bytes(b"".join(member(part) for part in parts) + member(b""))
        cmd = [exe, path, str(trials), "64", "2"]
        output = subprocess.run(cmd, capture_output=True, check=True, text=True)
        rows = list(csv.DictReader(output.stdout.splitlines()))
        assert len(rows) == trials * 4
        assert all(int(r["records"]) == count for r in rows)
        return {r["mode"]: int(r["retries"]) for r in rows}

    # An apparent pair of records begins exactly at a block start in an aux array.
    pad = 16384
    fake = record(bytes(pad) + record() * 2 + bytes(640))
    cut = len(record()) + 8 + pad
    retries = check([header + fake[:cut], fake[cut:] + record() * 250], 251, 1)
    assert retries["member"] == retries["dense"] == 1
    # Deliberately split every length-word byte, include an empty member
    # and end one window with an incomplete record.
    data = record() * 2300
    check(
        [
            header[:7],
            header[7:] + data[:10001],
            data[10001:10002],
            b"",
            data[10002:10003],
            data[10003:60012],
            data[60012:],
        ],
        2300,
        1,
    )
    # Far more members than scratch slots, with no aligned length words required.
    data = header + record() * 800
    check([data[i : i + 71] for i in range(0, len(data), 71)], 800, 1)
    check([header], 0, 1)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as root:
        run(sys.argv[1], Path(root))
