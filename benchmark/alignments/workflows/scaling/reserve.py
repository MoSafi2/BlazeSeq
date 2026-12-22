"""Interleave descriptor reservation and the original policy at eight cores."""

import csv
from pathlib import Path
import os
import random
import subprocess
from sweep import CASES

s = Path(__file__).parent
x = Path(".pixi/workflows")
z = x / "scaling"
r = x / "rolling"
os.sched_setaffinity(0, [8, 6, 10, 12, 2, 4, 14, 0])
os.environ["MODULAR_NUM_THREADS"] = "8"
rng = random.Random(67)
cases = list(CASES)
plans = {
    "batch": (r / "blaze", "batch"),
    "reserved_batch": (z / "reserve/blaze", "batch"),
    "B": (z / "variants", "B"),
    "C": (z / "variants", "C"),
    "reserved_C": (z / "reserve/variants", "C"),
}
with (s / "reserve.csv").open("w") as out, (s / "reserve.alloc.csv").open(
    "w"
) as counts:
    times = csv.writer(out, lineterminator="\n")
    alloc = csv.writer(counts, lineterminator="\n")
    times.writerow("trial,workflow,reader,seconds,cpu_seconds,peak_kib".split(","))
    alloc.writerow(
        "workflow,reader,requests,requested_bytes,block_requests,block_bytes".split(",")
    )
    for t in range(4):
        rng.shuffle(cases)
        for m in cases:
            check = sorted(
                (x / (("atac-flags" if m == "flags" else m) + ".ref"))
                .read_bytes()
                .splitlines()
            )
            order = list(plans)
            rng.shuffle(order)
            for name in order:
                binary, mode = plans[name]
                cmd = [binary, x / (CASES[m] + ".bam"), m, "8", mode]
                if t:
                    cmd = [r / "measure", *cmd]
                else:
                    cmd = ["env", f"LD_PRELOAD={z.resolve()}/kgen.so", *cmd]
                result = subprocess.run(
                    cmd, capture_output=True, check=True, timeout=90
                )
                rows = result.stdout.splitlines()
                if t:
                    stats = rows.pop().decode().split()
                assert sorted(rows) == check, (m, name)
                if t:
                    times.writerow([t, m, name, *stats])
                    out.flush()
                else:
                    vals = next(
                        line
                        for line in result.stderr.decode().splitlines()
                        if line.startswith("alloc ")
                    ).split()[1:]
                    alloc.writerow([m, name, *vals])
                    counts.flush()
            print(t, m, flush=True)
