"""Check actual loop diagnostics and gzip integrity through public APIs."""

import gzip
from pathlib import Path
import subprocess
import tempfile

FILES = {
    "fa": ">a\nACG\n",
    "fai": "a\t3\t3\t3\t4\n",
    "bed": "a\t0\t3\tb\t1\t+\n",
    "gff": "a\t.\tgene\t1\t3\t.\t+\t.\tID=a\n",
    "gtf": 'a\t.\tgene\t1\t3\t.\t+\t.\tgene_id "a";\n',
    "tsv": "a\tb\nc\td\n",
}

with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    for name, data in FILES.items():
        (root / name).write_text(data)
        (root / (name + ".data")).write_bytes(gzip.compress(data.encode()))
    data = bytearray(gzip.compress(b">a\n" + b"ACGT" * 2000000))
    (root / "short").write_bytes(data[:-4])
    data[-8] ^= 1
    (root / "crc").write_bytes(data)
    for flags in ([], ["-D", "ASSERT=all"]):
        result = subprocess.run(
            [
                "pixi",
                "run",
                "mojo",
                "run",
                "--Werror",
                "-I",
                ".",
                *flags,
                "tests/io/reader_probe.mojo",
                tmp + "/",
            ],
            capture_output=True,
            text=True,
        )
        if result.returncode or result.stderr.count("Record number:") != 6:
            raise SystemExit(
                result.stdout + result.stderr + "\nExpected six reader diagnostics"
            )
        print("Reader paths, gzip errors and six loop diagnostics passed", flags)
