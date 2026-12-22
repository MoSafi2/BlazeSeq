"""Interleave unmodified readers and placement probes, all work including reduction."""

import csv
import os
from pathlib import Path
import random
import subprocess
from sweep import CASES

s = Path(__file__).parent
x = Path(".pixi/workflows")
z = x / "scaling"
r = x / "rolling"
cpu = [8, 6, 10, 12, 2, 4, 14, 0]
rng = random.Random(67)
groups = [(m, n) for m in CASES for n in (4, 6, 8)]
with (s / "variants.csv").open("w") as out:
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(
        "trial,workflow,cores,reader,seconds,cpu_seconds,peak_kib".split(",")
    )
    for t in range(4):
        rng.shuffle(groups)
        for m, n in groups:
            if not t and n != 4:
                continue
            ref = "atac-flags" if m == "flags" else m
            check = sorted((x / (ref + ".ref")).read_bytes().splitlines())
            os.sched_setaffinity(0, cpu[:n])
            os.environ["MODULAR_NUM_THREADS"] = str(n)
            readers = ["scalar", "batch", "B", "C", "D"]
            rng.shuffle(readers)
            for name in readers:
                cmd = [
                    x / "measure",
                    r / "blaze" if name in ("scalar", "batch") else z / "variants",
                    x / (CASES[m] + ".bam"),
                    m,
                    str(n),
                    name,
                ]
                result = subprocess.run(cmd, capture_output=True, timeout=100)
                if result.returncode:
                    raise RuntimeError((cmd, result.stderr[:500]))
                rows = result.stdout.splitlines()
                stats = rows.pop().decode().split()
                assert sorted(rows) == check, (m, name)
                if t:
                    writer.writerow([t, m, n, name, *stats])
                    out.flush()
                print(t, m, n, name, *stats, flush=True)
