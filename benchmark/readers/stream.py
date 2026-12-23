"""Run each size in a fresh process, keeping the reader buffer fixed."""

import gzip
from pathlib import Path
import tempfile
import subprocess

with tempfile.TemporaryDirectory() as tmp:
    path = Path(tmp) / "seq"
    for size in (1, 64):
        for compressed in (False, True):
            with (gzip.open if compressed else open)(path, "wb") as out:
                out.write(b">seq\n")
                for _ in range(size):
                    out.write(b"ACGT" * 262144)
            print(size, "MiB", "gzip" if compressed else "plain", flush=True)
            subprocess.run(
                [
                    "pixi",
                    "run",
                    "mojo",
                    "run",
                    "-I",
                    ".",
                    "--Werror",
                    "benchmark/readers/stream.mojo",
                    path,
                    str(size * 1048576),
                ],
                check=True,
            )
