"""Emit verified BGZF payloads to stdout for an untimed byte comparison."""

from blazeseq import BgzfBackend, BgzfReader, FileReader
from blazeseq.io import read_into_span
from std.pathlib import Path
from std.sys import argv


def main() raises:
    var args = argv()
    var mode = BgzfBackend.zlib
    if args[1] == "libdeflate":
        mode = BgzfBackend.libdeflate
    elif args[1] != "zlib":
        raise Error("Expected libdeflate or zlib")
    var workers = Int(args[3]) if len(args) > 3 else 1
    var r = BgzfReader(FileReader(Path(args[2])), backend=mode, workers=workers)
    var buf = List[Byte](length=65536, fill=0)
    with open("/dev/stdout", "w") as f:
        while True:
            var got = Int(read_into_span(r, Span(buf), len(buf)))
            if not got:
                break
            f.write_bytes(Span(buf)[:got])
