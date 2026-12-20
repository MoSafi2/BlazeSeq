"""Rebuild small interoperability fixtures with samtools 1.25 and Python 3.11+."""
import gzip
from pathlib import Path
import struct
import subprocess
import zlib

root = Path(__file__).parent
sam = root / "reads.sam"
(root / "reads.sam.gz").write_bytes(gzip.compress(sam.read_bytes(), mtime=0))
raw = gzip.decompress(subprocess.check_output(["samtools", "view", "--no-PG", "-b", sam]))


def member(data):
    payload = zlib.compress(data, wbits=-15)
    return (bytes.fromhex("1f8b08040000000000ff060042430200")
            + struct.pack("<H", 25 + len(payload)) + payload
            + struct.pack("<II", zlib.crc32(data), len(data)))


def write(name, data):
    # Force the dictionary, record cores, and variable fields across members.
    (root / name).write_bytes(b"".join(member(data[i:i+23])
                                       for i in range(0, len(data), 23)) + member(b""))


write("reads.bam", raw)
write("truncated.bam", raw[:-1])
write("conflict.bam", raw.replace(b"LN:1000", b"LN:1001"))

# Let samtools encode a CG:B,I record larger than a BGZF member.
long_sam = (b"@SQ\tSN:ref\tLN:100000\nlong\t0\tref\t1\t30\t"
            + b"1M1I" * 32768 + b"\t*\t0\t0\t" + b"A" * 65536 + b"\t*\n")
(root / "long.bam").write_bytes(subprocess.check_output(
    ["samtools", "view", "--no-PG", "-b", "-"], input=long_sam))
