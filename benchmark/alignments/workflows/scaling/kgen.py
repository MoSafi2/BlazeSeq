from pathlib import Path
import csv
import subprocess
import os
from sweep import CASES

s = Path(__file__).parent
x = Path(".pixi/workflows")
z = x / "scaling"
r = x / "rolling"
subprocess.run(
    [
        "gcc",
        "-O3",
        "-Wall",
        "-Werror",
        "-fPIC",
        "-shared",
        s / "kgen.c",
        "-ldl",
        "-pthread",
        "-o",
        z / "kgen.so",
    ],
    check=True,
)
os.sched_setaffinity(0, [8, 6, 10, 12, 2, 4, 14, 0])
with (s / "kgen.csv").open("w") as out:
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(
        "workflow,reader,requests,requested_bytes,block_requests,block_bytes".split(",")
    )
    for mode, file in CASES.items():
        ref = "atac-flags" if mode == "flags" else mode
        for reader in ["views", "batches"]:
            result = subprocess.run(
                [
                    r / "blaze",
                    x / (file + ".bam"),
                    mode,
                    "8",
                    "batch" if reader == "batches" else "scalar",
                ],
                env=dict(
                    os.environ,
                    MODULAR_NUM_THREADS="8",
                    LD_PRELOAD=str(z.resolve() / "kgen.so"),
                ),
                capture_output=True,
                timeout=120,
            )
            assert result.returncode == 0, result.stderr[:500]
            assert sorted(result.stdout.splitlines()) == sorted(
                (x / (ref + ".ref")).read_bytes().splitlines()
            )
            vals = next(
                line
                for line in result.stderr.decode().splitlines()
                if line.startswith("alloc ")
            ).split()[1:]
            assert int(vals[0]) > 0
            writer.writerow([mode, reader, *vals])
            out.flush()
