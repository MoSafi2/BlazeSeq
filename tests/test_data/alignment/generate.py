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
write("reads.sam.bgz", sam.read_bytes())
write("truncated.bam", raw[:-1])
write("conflict.bam", raw.replace(b"LN:1000", b"LN:1001"))

# Let samtools encode a CG:B,I record larger than a BGZF member.
long_sam = (b"@SQ\tSN:ref\tLN:100000\nlong\t0\tref\t1\t30\t"
            + b"1M1I" * 32768 + b"\t*\t0\t0\t" + b"A" * 65536 + b"\t*\n")
(root / "long.bam").write_bytes(subprocess.check_output(
    ["samtools", "view", "--no-PG", "-b", "-"], input=long_sam))

# Exercise the largest inline CIGAR alongside the CG encoding in long.bam.
# The first row uses every BAM base code and every standard CIGAR opcode.
edges = (
    b"@SQ\tSN:ref\tLN:100000\n"
    + b"q" * 254
    + b"\t3153\tref\t1\t254\t1H2S3M1I2D3N1P4=6X1H\t=\t100000\t-2147483648"
    + b"\t=ACMGRSVTWYHKDBN\t!~~~~~~~~~~~~~~!\tXA:A:a\tXb:H:ABCD\tX0:B:I,0,4294967295\n"
    + b"inline\t256\tref\t2\t0\t"
    + b"1M1I" * 32767 + b"1M\t*\t0\t2147483647\t" + b"C" * 65535 + b"\t*\n"
)
(root / "edges.bam").write_bytes(subprocess.check_output(
    ["samtools", "view", "--no-PG", "-b", "-"], input=edges))

# Sorted input includes placed and unplaced unmapped reads and a skip
# crossing a linear-index window.
indexed = root / "indexed.bam"
subprocess.run(["samtools", "view", "--no-PG", "-bo", indexed, root / "indexed.sam"], check=True)
for fmt in ("-b", "-c"):
    subprocess.run(["samtools", "index", fmt, indexed], check=True)

# Split SAM headers and records across BGZF members and index independently.
sam_bgzf = root / "indexed.sam.bgz"
write(sam_bgzf.name, (root / "indexed.sam").read_bytes())
subprocess.run(["samtools", "index", "-c", sam_bgzf], check=True)
subprocess.run(["samtools", "index", "-b", sam_bgzf], check=True)

# Optional cross-check fixture: run the noodles-sam 0.96.0 sam_index example
# on indexed.sam.bgz and redirect stdout to indexed.noodles.csi.
