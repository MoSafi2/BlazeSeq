"""Hold p=12 fixed while changing socket placement on the dual Broadwell host."""

import csv
import os
from pathlib import Path
import random
import subprocess
from sweep import CASES

d = Path.cwd()
masks = {
    "socket0": list(range(12)),
    "socket1": list(range(14, 26)),
    "split": [*range(6), *range(14, 20)],
}
for cpu in range(28):
    package = Path(f"/sys/devices/system/cpu/cpu{cpu}/topology/physical_package_id")
    assert int(package.read_text()) == cpu // 14
os.environ["MODULAR_NUM_THREADS"] = "12"
rng = random.Random(67)
cases = [(mode, name) for mode in ("flags", "hp1") for name in masks]
with (d / "topology.csv").open("w") as out:
    w = csv.writer(out, lineterminator="\n")
    w.writerow("trial,workflow,placement,seconds,cpu_seconds,peak_kib".split(","))
    for t in range(4):
        rng.shuffle(cases)
        for mode, placement in cases:
            os.sched_setaffinity(0, masks[placement])
            assert os.sched_getaffinity(0) == set(masks[placement])
            proc = subprocess.run(
                [
                    d / "measure",
                    d / "blaze",
                    d / (CASES[mode] + ".bam"),
                    mode,
                    "12",
                    "scalar",
                ],
                capture_output=True,
                check=True,
                timeout=60,
            )
            rows = proc.stdout.splitlines()
            stats = rows.pop().decode().split()
            ref = d / ("atac-flags.ref" if mode == "flags" else "hp1.ref")
            assert sorted(rows) == sorted(ref.read_bytes().splitlines())
            if t:
                w.writerow([t, mode, placement, *stats])
                out.flush()
