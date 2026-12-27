"""Produce independent interoperability fixtures in a fresh test directory."""
from std.sys import argv
from blazeseq import (
    BamWriter,
    BamReader,
    Index,
    IndexFormat,
    open_writer,
    AlignmentHeader,
)
from blazeseq.io.bgzf_writer import BgzfEncoder
from blazeseq.io.writers import BufferedWriter, FileWriter


def main() raises:
    var args = argv()
    var root = String(args[1])
    var src = String(args[2])
    for fmt in [IndexFormat.bai, IndexFormat.csi]:
        var label = String("bai" if fmt == IndexFormat.bai else "csi")
        var path = root + "/" + label + ".bam"
        var reader = BamReader(src)
        with BamWriter(
            path, reader.header(), workers=4, index=True, index_format=fmt
        ) as writer:
            while case .some(row) = reader.next_view():
                writer.write_raw(row)
        var idx = Index.build(path, format=fmt)
        idx.write(path + ".second." + label)

    for suffix in [".sam.gz", ".sam.bgz"]:
        var reader = BamReader(src)
        with open_writer(
            root + "/copy" + suffix, reader.header(), workers=3
        ) as writer:
            while case .some(row) = reader.next_view():
                writer.write(row)
    with BamWriter(root + "/empty.bam", AlignmentHeader()) as writer:
        writer.flush()
    var payload = List[Byte]()
    var state = UInt32(17)
    for _ in range(600000):
        state = state * 1664525 + 1013904223
        payload.append(Byte(state >> 24))
    for level in [0, 6, 12]:
        with BufferedWriter(
            BgzfEncoder(
                FileWriter(root + "/" + String(level)), workers=4, level=level
            )
        ) as writer:
            writer.write_bytes(payload)
