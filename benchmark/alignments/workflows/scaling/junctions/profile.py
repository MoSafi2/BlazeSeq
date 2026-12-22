"""Separate caller-only perf runs and matched ordinary loop vs cursor controls."""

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
    data = list(csv.DictReader(f))
assert len(data) == 144
ref = {int(x["stage"]): (x["check"], x["sha256"]) for x in data}
rng = random.Random(631)
with (d / "profile.csv").open("w") as stream:
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(
        "trial,tool,stage,scan_wall,caller_cpu,emit_cpu,instructions,cycles,branches,misses".split(
            ","
        )
    )
    for t in range(4):
        order = [
            (k, i)
            for k in ["blaze", "hts", "noodles", "cursor"]
            for i in range(6)
            if k != "cursor" or i in (2, 5)
        ]
        if not t:
            order = [(k, 5) for k in ["blaze", "cursor", "hts", "noodles"]]
        rng.shuffle(order)
        for k, i in order:
            report = d / "perf.csv"
            events = ["instructions", "cycles", "branches", "branch-misses"]
            if t:
                perf = [
                    "perf",
                    "stat",
                    "--no-inherit",
                    "-x,",
                    "-o",
                    report,
                    "-e",
                    ",".join("cpu_core/" + e + "/u" for e in events),
                ]
            else:
                perf = [
                    "perf",
                    "record",
                    "--no-inherit",
                    "-e",
                    "cpu_core/cycles/upp",
                    "-c",
                    "1000003",
                    "-o",
                    d / (k + ".data"),
                ]
            with (d / "profile.out").open("wb") as out:
                p = subprocess.run(
                    [*perf, "--", d / k, r / "rna.bam", str(i), "8"],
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
            lines = (d / "profile.out").read_bytes().splitlines()
            assert (
                lines[0].decode(),
                hashlib.sha256(b"\n".join(sorted(lines[1:]))).hexdigest(),
            ) == ref[i]
            print(t, k, i, (b[1] - a[1]) / 1e9, flush=True)
            if t:
                with report.open() as f:
                    rows = [
                        line
                        for line in csv.reader(f)
                        if len(line) > 4 and line[2].startswith("cpu_core/")
                    ]
                assert len(rows) == 4, rows
                vals = []
                for name, line in zip(events, rows):
                    assert name in line[2] and float(line[4]) > 98, line
                    vals.append(int(line[0]))
                writer.writerow(
                    [
                        t,
                        k,
                        i,
                        (b[0] - a[0]) / 1e9,
                        (b[1] - a[1]) / 1e9,
                        (c[1] - b[1]) / 1e9,
                        *vals,
                    ]
                )
                stream.flush()
