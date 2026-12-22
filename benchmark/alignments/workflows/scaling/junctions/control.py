"""Previous full workflow binaries, plus the same B pipeline using cursor()."""

import csv
import os
import random
import subprocess
import sys
import time
from pathlib import Path

d = Path(".pixi/workflows/scaling/junctions")
r = Path(".pixi/workflows/rolling")
os.environ.pop("MODULAR_THREAD_BUSY_WAIT_US", None)
ref = sorted((r / "junctions.ref").read_bytes().splitlines())
rng = random.Random(631)
guards = "--guards" in sys.argv
with (d / ("application.csv" if guards else "control.csv")).open("w") as stream:
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(["cores", "trial", "tool", "total_wall"])
    for cores, reps in [(8, 5)] if guards else [(8, 5), (4, 3)]:
        os.environ["MODULAR_NUM_THREADS"] = str(cores)
        os.sched_setaffinity(0, [8, 6, 10, 12, 2, 4, 14, 0][:cores])
        for t in range(reps + 1):
            order = ["blaze", "cursor", "hts", "noodles"]
            if guards:
                order.extend(["both", "both_cursor"])
            rng.shuffle(order)
            for k in order:
                exe = {
                    "blaze": d.parent / "variants",
                    "cursor": d / "variants_cursor",
                    "both": d / "both/variants",
                    "both_cursor": d / "both/variants_cursor",
                }.get(k, r / k)
                args = [exe, r / "rna.bam", "junctions", str(cores)]
                if k not in ("hts", "noodles"):
                    args.append("B")
                with (d / "control.out").open("wb") as out:
                    start = time.monotonic_ns()
                    subprocess.run(args, stdout=out, check=True)
                    elapsed = (time.monotonic_ns() - start) / 1e9
                assert sorted((d / "control.out").read_bytes().splitlines()) == ref
                if t:
                    writer.writerow([cores, t, k, elapsed])
                    stream.flush()
