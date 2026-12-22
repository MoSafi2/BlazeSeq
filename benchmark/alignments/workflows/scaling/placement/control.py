"""Local paired observer-effect check with the same Broadwell binaries."""

import csv
from pathlib import Path
import os
import subprocess
from statistics import median

s = Path(__file__).parent
x = Path(".pixi/workflows")
z = x / "scaling"
r = x / "rolling"
b = z / "placement"
os.sched_setaffinity(0, [8, 6, 10, 12, 2, 4, 14, 0])
os.environ.update(
    MODULAR_NUM_THREADS="8", LD_LIBRARY_PATH=str((z / "pack/lib").resolve())
)
with (s / "control.csv").open("w") as f:
    writer = csv.writer(f, lineterminator="\n")
    writer.writerow(
        "trial,workflow,reader,seconds,cpu_seconds,peak_kib,voluntary".split(",")
    )
    import resource

    for m, file in [("mapq", "rna"), ("hp1", "ont")]:
        samples = {"A": [], "probe": []}
        for t in range(5):
            for k in ["A", "probe"] if t % 2 else ["probe", "A"]:
                before = resource.getrusage(resource.RUSAGE_CHILDREN)
                result = subprocess.run(
                    [
                        r / "measure",
                        z / "pack/blaze" if k == "A" else b / "traced",
                        r / (file + ".bam"),
                        m,
                        "8",
                        "scalar",
                    ],
                    capture_output=True,
                    check=True,
                    timeout=60,
                )
                after = resource.getrusage(resource.RUSAGE_CHILDREN)
                rows = result.stdout.splitlines()
                stats = rows.pop().decode().split()
                assert sorted(rows) == sorted(
                    (r / (m + ".ref")).read_bytes().splitlines()
                )
                if t:
                    samples[k].append(float(stats[0]))
                    writer.writerow([t, m, k, *stats, after.ru_nvcsw - before.ru_nvcsw])
        print(m, median(samples["probe"]) / median(samples["A"]))
