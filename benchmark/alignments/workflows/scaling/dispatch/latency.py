"""Measure file open through first returned alignment in separate short processes."""

import csv
from pathlib import Path
import os
import random
import select
import subprocess
import sys
from run import plans, CASES

d = Path.cwd()
host = sys.argv[1]
assert host in ("i7", "xeon")
budgets = [8] if host == "i7" else [8, 12, 28]
mask = [8, 6, 10, 12, 2, 4, 14, 0] if host == "i7" else list(range(28))
os.environ.pop("MODULAR_THREAD_BUSY_WAIT_US", None)
rng = random.Random(67)
groups = [(m, p) for m in ["mapq", "hp1", "flags"] for p in budgets]
with open(host + ".latency.csv", "w") as stream:
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(["trial", "workflow", "cores", "plan", "first_ns"])
    for t in range(6):
        rng.shuffle(groups)
        for m, p in groups:
            os.sched_setaffinity(0, mask[:p])
            assert os.sched_getaffinity(0) == set(mask[:p])
            os.environ["MODULAR_NUM_THREADS"] = str(p)
            choices = list(plans(m, p).items())
            rng.shuffle(choices)
            for name, (exe, n, path, width, cap) in choices:
                cmd = [d / exe, d / (CASES[m] + ".bam"), m, str(n)]
                if path:
                    cmd += [path, str(width), str(cap)]
                with subprocess.Popen(
                    cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE
                ) as proc:
                    try:
                        if not select.select([proc.stderr], [], [], 10)[0]:
                            raise TimeoutError(cmd)
                        line = proc.stderr.readline().split()
                        assert line and line[0] == b"first" and int(line[1]) > 0, (
                            cmd,
                            line,
                        )
                        if t:
                            writer.writerow([t, m, p, name, int(line[1])])
                    finally:
                        if proc.poll() is None:
                            proc.terminate()
            stream.flush()
