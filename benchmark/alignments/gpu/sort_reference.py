"""Generate a dictionary-matched all-N FASTA solely for benchmark BAM sorting."""
import gzip
import struct
import sys
from pathlib import Path


def build(src, prefix):
    with gzip.open(src, "rb") as bam, Path(prefix+".fa").open("xb") as fa, \
            Path(prefix+".dict").open("x") as meta, Path(prefix+".fa.fai").open("x") as fai:
        def word():
            return struct.unpack("<i", bam.read(4))[0]
        if bam.read(4) != b"BAM\x01":
            raise ValueError("Invalid BAM magic")
        bam.read(word())
        meta.write("@HD\tVN:1.6\n")
        lines = (b"N"*1000+b"\n") * 1000
        for _ in range(word()):
            name = bam.read(word())[:-1].decode()
            length = word()
            fa.write(f">{name}\n".encode())
            width = min(length, 1000)
            meta.write(f"@SQ\tSN:{name}\tLN:{length}\n")
            fai.write(f"{name}\t{length}\t{fa.tell()}\t{width}\t{width+1}\n")
            for _ in range(length//1000000):
                fa.write(lines)
            fa.write(lines[:(length%1000000)//1000*1001])
            if length%1000:
                fa.write(b"N"*(length%1000)+b"\n")


if __name__ == "__main__":
    build(*sys.argv[1:])
