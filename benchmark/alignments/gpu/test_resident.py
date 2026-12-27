"""Match a split record length and reject malformed rows before compression."""
import filecmp
from pathlib import Path
import struct
import subprocess
import sys
import tempfile

from test_bam_device import record
from test_inflate import member


def run(resident, host, folder):
    text = b"@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:r\tLN:1000\n"
    header = (b"BAM\1" + struct.pack("<i", len(text)) + text
              + struct.pack("<ii", 1, 2) + b"r\0" + struct.pack("<i", 1000))
    src = folder / "in.bam"
    out = folder / "out.bam"
    ref = folder / "ref.bam"

    def write(data):
        with src.open("wb") as stream:
            for i in range(0, len(data), 65536):
                stream.write(member(data[i:i+65536], 1))
            stream.write(member(b""))

    # Two bytes of the final length word occur just before the 32 MiB cut.
    size = 32 * 1024**2 - len(header) - 2
    unit = record(bytes(65536 - len(record()) - 8))
    last = record(bytes(size % len(unit) - len(record()) - 8))
    payload = header + unit * (size // len(unit)) + last
    assert len(payload) == 32 * 1024**2 - 2
    write(payload + record(bytes(90000)))
    cmd = [resident, src, out, "1", "512"]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
    subprocess.run([host, src, ref, "16", "32", "1"], check=True, stdout=subprocess.DEVNULL)
    for suffix in ("", ".bai"):
        if not filecmp.cmp(str(out)+suffix, str(ref)+suffix, shallow=False):
            raise ValueError("Host and device output differ")

    bad = bytearray(record())
    struct.pack_into("<i", bad, 4, 99)
    for row in (bad, record()[:-1]):
        write(header + row)
        if not subprocess.run(cmd, capture_output=True).returncode:
            raise ValueError("Accepted invalid input")
    print("Split length, multi-member record, invalid ID and truncation checks passed")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        run(sys.argv[1], sys.argv[2], Path(tmp))
