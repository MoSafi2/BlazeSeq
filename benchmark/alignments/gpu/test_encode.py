"""Check each BGZF member independently, including CRC, size and EOF."""
from pathlib import Path
import random
import struct
import subprocess
import sys
import tempfile
import zlib

BLOCK = 65280
HEADER = bytes.fromhex("1f8b08040000000000ff060042430200")
EOF_MARKER = HEADER + bytes.fromhex("1b0003000000000000000000")


def verify(path, raw):
    stored = 0
    with path.open("rb") as f, raw.open("rb") as src:
        while chunk := src.read(BLOCK):
            header = f.read(18)
            if header[:16] != HEADER:
                raise ValueError("Invalid BGZF header")
            size = struct.unpack_from("<H", header, 16)[0] + 1
            if not 28 <= size <= 65536:
                raise ValueError("Invalid BGZF size")
            body = f.read(size - 18)
            decoder = zlib.decompressobj(31)
            decoded = decoder.decompress(header + body)
            if decoded != chunk or not decoder.eof or decoder.unused_data:
                raise ValueError("Invalid block length or payload")
            stored += body[0] == 1
        if f.read() != EOF_MARKER:
            raise ValueError("Missing or repeated EOF")
    return stored


def edges(exe):
    with tempfile.TemporaryDirectory() as folder:
        raw = Path(folder) / "raw"
        target = Path(folder) / "out.bgz"
        rng = random.Random(67)
        for size in (0, 1, BLOCK-1, BLOCK, BLOCK+1, 16*BLOCK, 32*BLOCK+37):
            raw.write_bytes(rng.randbytes(size))
            subprocess.run([exe, raw, target, "gpu", "1", "1", "0"],
                           check=True, stdout=subprocess.DEVNULL)
            stored = verify(target, raw)
            if size > 16*BLOCK and not stored:
                raise ValueError("Stored block fallback untested")
        print("BGZF edge cases passed")


if __name__ == "__main__":
    edges(sys.argv[1])
