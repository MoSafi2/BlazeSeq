"""Standalone consumer for scripts/check_writer.py."""

from blazeseq import open_writer
from std.sys import argv


def main() raises:
    var root = String(argv()[1]) + "/"
    var data = List[Byte](fill=0, length=131099)
    var x: UInt32 = 41
    for i in range(len(data)):
        x = x * 1664525 + 1013904223
        data[i] = Byte(x >> 24)
    with open_writer(root + "empty.gz") as w:
        w.write("")
    with open_writer(root + "plain.gz", compression=.plain) as w:
        w.write_bytes(data)
    for level in [0, 1, 6, 9]:
        var path = root + String(level)
        with open_writer(path, compression=.gzip, level=level) as w:
            w.write_bytes(data[:65535])
            w.flush()
            # Capture only the bytes visible before finalization.
            with open(path, "r") as f:
                with open_writer(path + ".prefix") as prefix:
                    prefix.write_bytes(f.read_bytes())
            w.flush()
            w.write_bytes(data[65535:])
