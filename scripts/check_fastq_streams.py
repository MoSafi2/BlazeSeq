"""Check FIFO acquisition and separate FASTQ diagnostics from piped data."""

import gzip
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def main():
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "streams"
        subprocess.run(
            [
                "pixi",
                "run",
                "mojo",
                "build",
                "--Werror",
                "-I",
                ".",
                "tests/fastq/stream_contract.mojo",
                "-o",
                exe,
            ],
            check=True,
        )
        result = subprocess.run([exe], capture_output=True, check=True, timeout=10)
        assert result.stdout == b"ok\n1\n", result.stdout
        assert result.stderr.count(b"Sequence id") == 2, result.stderr
        left, right = Path(tmp) / "R1", Path(tmp) / "R2"
        os.mkfifo(left)
        os.mkfifo(right)
        for compressed in (False, True):
            with subprocess.Popen(
                [sys.executable, __file__, left, right, str(int(compressed))]
            ) as producer:
                try:
                    result = subprocess.run(
                        [exe, left, right], check=True, capture_output=True, timeout=10
                    )
                    assert result.stdout == b"a b\n", result.stdout
                    assert producer.wait(timeout=5) == 0
                finally:
                    if producer.poll() is None:
                        producer.kill()


if __name__ == "__main__":
    if len(sys.argv) == 1:
        main()
    else:
        # Open both FIFO writers before emitting a single byte to either one.
        encode = gzip.compress if int(sys.argv[3]) else bytes
        with open(sys.argv[1], "wb") as left, open(sys.argv[2], "wb") as right:
            left.write(encode(b"@a\nC\n+\nI\n"))
            right.write(encode(b"@b\nT\n+\nI\n"))
