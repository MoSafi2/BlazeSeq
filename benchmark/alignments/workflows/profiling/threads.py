"""Sample per-thread scheduled time and caller state without instrumenting Mojo."""

import csv
import os
import subprocess
import time
from collections import Counter
from pathlib import Path

x = Path(".pixi/workflows")
p = x / "perf4"
os.environ["MODULAR_NUM_THREADS"] = "4"
name = (
    "threads-zero.csv"
    if os.getenv("MODULAR_THREAD_BUSY_WAIT_US") == "0"
    else "threads.csv"
)
with Path(__file__).with_name(name).open("w") as out:
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(
        [
            "workflow",
            "reader",
            "elapsed_s",
            "caller_s",
            "workers_s",
            "worker_count",
            "caller_running_samples",
            "caller_sleeping_samples",
        ]
    )
    for file, mode in [("rna", "mapq"), ("atac", "flags"), ("ont", "hp1")]:
        for reader in ["scalar", "batch"]:
            command = [
                "taskset",
                "-c",
                "8,6,10,12",
                p / "blaze",
                x / (file + ".bam"),
                mode,
                "4",
                reader,
            ]
            start = time.monotonic()
            proc = subprocess.Popen(command, stdout=subprocess.PIPE)
            root = Path(f"/proc/{proc.pid}/task")
            times = {}
            states = Counter()
            while proc.poll() is None:
                try:
                    for thread in root.iterdir():
                        times[int(thread.name)] = int(
                            (thread / "schedstat").read_text().split()[0]
                        )
                    states[(root / str(proc.pid) / "stat").read_text().split()[2]] += 1
                except (FileNotFoundError, ProcessLookupError):
                    pass
                time.sleep(0.003)
            elapsed = time.monotonic() - start
            data = proc.communicate()[0]
            ref = "atac-flags" if mode == "flags" else mode
            assert proc.returncode == 0 and sorted(data.splitlines()) == sorted(
                (x / (ref + ".ref")).read_bytes().splitlines()
            )
            caller = times.pop(proc.pid)
            writer.writerow(
                [
                    mode,
                    reader,
                    round(elapsed, 4),
                    round(caller / 1e9, 4),
                    round(sum(times.values()) / 1e9, 4),
                    len(times),
                    states["R"],
                    states["S"],
                ]
            )
            out.flush()
