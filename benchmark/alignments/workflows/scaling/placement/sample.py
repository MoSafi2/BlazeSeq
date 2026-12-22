"""Cross-check probe CPU with external scheduling samples from the normal reader."""

import csv
import os
from pathlib import Path
import subprocess
import time
from sweep import CASES


def observe():
    d = Path.cwd()
    with open("scheduler.csv", "w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            "workflow,cores,workers,wall_s,caller_s,worker_s,caller_switches,worker_switches,caller_ready_s,worker_ready_s".split(
                ","
            )
        )
        for m in ["mapq", "hp1"]:
            for p, n in [(4, 4), (8, 8), (12, 12), (28, 28), (28, 8)]:
                os.sched_setaffinity(0, range(p))
                os.environ["MODULAR_NUM_THREADS"] = str(p)
                observed = {}
                with open("sample.out", "wb") as out:
                    start = time.monotonic()
                    proc = subprocess.Popen(
                        [d / "blaze", d / (CASES[m] + ".bam"), m, str(n), "scalar"],
                        stdout=out,
                    )
                    root = Path(f"/proc/{proc.pid}/task")
                    while proc.poll() is None:
                        for thread in list(root.glob("[0-9]*")):
                            try:
                                observed[thread.name] = list(
                                    map(int, (thread / "schedstat").read_text().split())
                                )
                            except (FileNotFoundError, ProcessLookupError):
                                pass
                        time.sleep(0.01)
                    wall = time.monotonic() - start
                assert proc.returncode == 0
                assert sorted(Path("sample.out").read_bytes().splitlines()) == sorted(
                    (d / (m + ".ref")).read_bytes().splitlines()
                )
                c, ready, switches = observed.pop(str(proc.pid))
                worker, wready, wswitches = map(sum, zip(*observed.values()))
                writer.writerow(
                    [
                        m,
                        p,
                        n,
                        round(wall, 6),
                        c / 1e9,
                        worker / 1e9,
                        switches,
                        wswitches,
                        ready / 1e9,
                        wready / 1e9,
                    ]
                )
                f.flush()
                print(
                    "sched",
                    m,
                    p,
                    n,
                    round(wall, 3),
                    round(c / 1e9, 3),
                    round(worker / 1e9, 3),
                    flush=True,
                )
