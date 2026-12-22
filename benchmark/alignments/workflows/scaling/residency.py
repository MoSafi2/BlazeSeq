"""Measure caller and worker CPU service outside the driver using Linux schedstat."""

import argparse
import csv
import os
import subprocess
import time
from pathlib import Path
from sweep import CASES

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "--xeon",
    action="store_true",
    help="Sample the two 4-core BlazeSeq paths in the staged Xeon directory",
)
args = parser.parse_args()
d = Path.cwd() if args.xeon else Path(".pixi/workflows/rolling")
readers = ["views", "batches"] if args.xeon else ["views", "batches", "hts", "noodles"]

cpu = [0, 1, 2, 3] if args.xeon else [8, 6, 10, 12, 2, 4, 14, 0]
with Path(__file__).with_name("residency.csv").open("w") as out:
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(
        "workflow,cores,reader,seconds,caller_s,worker_s,caller_ready_s,caller_switches,workers_seen".split(
            ","
        )
    )
    for n in [4] if args.xeon else [4, 8]:
        os.environ["MODULAR_NUM_THREADS"] = str(n)
        for mode, file in CASES.items():
            ref = "atac-flags" if mode == "flags" else mode
            check = sorted((d / (ref + ".ref")).read_bytes().splitlines())
            for reader in readers:
                mojo = reader in ("views", "batches")
                cmd = [
                    "taskset",
                    "-c",
                    ",".join(map(str, cpu[:n])),
                    d / ("blaze" if mojo else reader),
                    d / (file + ".bam"),
                    mode,
                    str(n),
                ]
                if mojo:
                    cmd.append("batch" if reader == "batches" else "scalar")
                with (d / "resident.out").open("wb") as fileout:
                    start = time.monotonic()
                    proc = subprocess.Popen(cmd, stdout=fileout)
                    root = Path(f"/proc/{proc.pid}/task")
                    observed = {}
                    while proc.poll() is None:
                        try:
                            for thread in root.iterdir():
                                observed[int(thread.name)] = list(
                                    map(int, (thread / "schedstat").read_text().split())
                                )
                        except (FileNotFoundError, ProcessLookupError):
                            pass
                        time.sleep(0.003)
                    wall = time.monotonic() - start
                assert (
                    proc.returncode == 0
                    and sorted((d / "resident.out").read_bytes().splitlines()) == check
                )
                c, ready, switches = observed.pop(proc.pid)
                w = sum(x[0] for x in observed.values())
                writer.writerow(
                    [
                        mode,
                        n,
                        reader,
                        round(wall, 6),
                        c / 1e9,
                        w / 1e9,
                        ready / 1e9,
                        switches,
                        len(observed),
                    ]
                )
                out.flush()
