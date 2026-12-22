"""Full compressed scans. Keep driver, worker allocation and affinity fixed per pair."""

import csv
import hashlib
import os
import random
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sweep import CASES, RECORDS  # noqa: E402

root = Path(".pixi/workflows")
r = root / "rolling"
v = root / "scaling/bounds"
cpus = [8, 6, 10, 12, 2, 4, 14, 0]
assert (
    len(
        {
            Path(
                f"/sys/devices/system/cpu/cpu{i}/topology/thread_siblings_list"
            ).read_text()
            for i in cpus
        }
    )
    == 8
)
os.environ.pop("MODULAR_THREAD_BUSY_WAIT_US", None)
rng = random.Random(631)


def digest(b):
    return hashlib.sha256(b"\n".join(sorted(b.splitlines())) + b"\n").hexdigest()


refs = {
    m: digest((r / (("atac-flags" if m == "flags" else m) + ".ref")).read_bytes())
    for m in CASES
}
plans = {"hts": (r / "hts", []), "noodles": (r / "noodles", [])}
for label in ("before", "after"):
    for path, mode in [("B", "B"), ("views", "scalar"), ("batches", "batch")]:
        exe = "B" if path == "B" else "public"
        plans[f"{label}-{path}"] = (v / f"{label}-{exe}", [mode])

with (v / "runs.csv").open("w") as stream:
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(
        "trial,workflow,cores,reader,seconds,cpu_seconds,peak_kib,records_s,sha256".split(
            ","
        )
    )
    for t in range(4):
        groups = (
            [(m, n) for m in CASES for n in (4, 8)]
            if t
            else [(m, 8) for m in ("flags", "junctions", "hp1")]
        )
        rng.shuffle(groups)
        for m, n in groups:
            os.sched_setaffinity(0, cpus[:n])
            assert os.sched_getaffinity(0) == set(cpus[:n])
            os.environ["MODULAR_NUM_THREADS"] = str(n)
            names = list(plans)
            rng.shuffle(names)
            for name in names:
                exe, args = plans[name]
                cmd = [r / "measure", exe, r / (CASES[m] + ".bam"), m, str(n), *args]
                run = subprocess.run(cmd, capture_output=True, timeout=120)
                if run.returncode:
                    raise RuntimeError((cmd, run.stderr[:1024]))
                output, stats = run.stdout.rstrip(b"\n").rsplit(b"\n", 1)
                wall, cpu, rss = stats.decode().split()
                assert digest(output) == refs[m], (m, name)
                writer.writerow(
                    [
                        t,
                        m,
                        n,
                        name,
                        wall,
                        cpu,
                        rss,
                        round(RECORDS[CASES[m]] / float(wall)),
                        refs[m],
                    ]
                )
                stream.flush()
                print(t, m, n, name, wall, flush=True)
