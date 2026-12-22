"""Checked bounds experiments using caller-only events and the same output controls."""

import csv
import hashlib
import os
import random
import subprocess
from pathlib import Path

d = Path(".pixi/workflows/scaling/junctions")
r = Path(".pixi/workflows/rolling")
os.environ["MODULAR_NUM_THREADS"] = "8"
os.environ.pop("MODULAR_THREAD_BUSY_WAIT_US", None)
os.sched_setaffinity(0, [8, 6, 10, 12, 2, 4, 14, 0])
with (d / "runs.csv").open() as f:
    ref = {int(x["stage"]): (x["check"], x["sha256"]) for x in csv.DictReader(f)}
rng = random.Random(631)
with (d / "bounds.csv").open("w") as stream:
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(
        ["trial", "tool", "stage", "caller_cpu", "wall", "instructions", "branches"]
    )
    for t in range(1, 4):
        order = [
            (k, i) for i in [0, 1, 2, 5] for k in ["blaze", "core", "word", "both"]
        ]
        rng.shuffle(order)
        for k, i in order:
            report = d / "perf.csv"
            binary = d / k if k == "blaze" else d / k / "driver"
            with (d / "bounds.out").open("wb") as out:
                p = subprocess.run(
                    [
                        "perf",
                        "stat",
                        "--no-inherit",
                        "-x,",
                        "-o",
                        report,
                        "-e",
                        "cpu_core/instructions/u,cpu_core/branches/u",
                        "--",
                        binary,
                        r / "rna.bam",
                        str(i),
                        "8",
                    ],
                    stdout=out,
                    stderr=subprocess.PIPE,
                    timeout=60,
                )
            assert p.returncode == 0, p.stderr
            a, b, c = [
                list(map(int, line.split()[1:]))
                for line in p.stderr.splitlines()
                if line.startswith(b"stamp ")
            ]
            lines = (d / "bounds.out").read_bytes().splitlines()
            assert (
                lines[0].decode(),
                hashlib.sha256(b"\n".join(sorted(lines[1:]))).hexdigest(),
            ) == ref[i]
            rows = [
                row
                for row in csv.reader(report.read_text().splitlines())
                if len(row) > 4 and row[2].startswith("cpu_core/")
            ]
            assert len(rows) == 2 and all(float(row[4]) > 98 for row in rows)
            writer.writerow(
                [
                    t,
                    k,
                    i,
                    (b[1] - a[1]) / 1e9,
                    (b[0] - a[0]) / 1e9,
                    *[int(row[0]) for row in rows],
                ]
            )
            stream.flush()
