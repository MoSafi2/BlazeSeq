"""Verify gzip stream boundaries independently of the BlazeSeq reader."""

import gzip
from pathlib import Path
import subprocess
import tempfile
import zlib


def main():
    source = bytearray()
    x = 41
    for _ in range(131099):
        x = (x * 1664525 + 1013904223) & 0xFFFFFFFF
        source.append(x >> 24)

    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        subprocess.run(
            ["pixi", "run", "mojo", "run", "--Werror", "-I", ".",
             "tests/io/writer_interop.mojo", tmp],
            check=True,
        )
        empty = (root / "empty.gz").read_bytes()
        assert empty.startswith(b"\x1f\x8b") and gzip.decompress(empty) == b""
        assert (root / "plain.gz").read_bytes() == source
        for level in (0, 1, 6, 9):
            raw = (root / str(level)).read_bytes()
            prefix = (root / f"{level}.prefix").read_bytes()
            assert raw.startswith(prefix)
            decoder = zlib.decompressobj(wbits=31)
            assert decoder.decompress(prefix) == source[:65535]
            assert not decoder.eof
            assert decoder.decompress(raw[len(prefix):]) == source[65535:]
            assert decoder.eof and not decoder.unused_data
            assert gzip.decompress(raw) == source
    print("Gzip overrides, empty stream, sync flush and single trailer verified")


if __name__ == "__main__":
    main()
