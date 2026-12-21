"""Time complete processes with the same CPU affinity and checked inputs."""

import argparse
import csv
import itertools
from pathlib import Path
import os
import random
import subprocess
import sys
import time

from run import FILES, verify


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("tools", type=Path)
    parser.add_argument("--cpus", required=True, help="Comma-separated logical CPU IDs")
    parser.add_argument("--workers", type=int, nargs="+", default=[1, 2, 4])
    parser.add_argument("--rounds", type=int, default=3)
    args = parser.parse_args()
    scan = args.tools / "scan"
    subprocess.run(
        ["pixi", "run", "mojo", "build", "--Werror", "-I", ".",
         "benchmark/alignments/scan.mojo", "-o", scan], check=True,
    )
    os.sched_setaffinity(0, set(map(int, args.cpus.split(","))))
    env, builds = verify(args)
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["round", "file", "workload", "reader", "backend", "workers", "seconds", "result"])
    rng = random.Random(671)
    cases = list(itertools.product(FILES, ("bgzf", "bam"), builds, args.workers))
    for trial in range(1, args.rounds + 1):
        rng.shuffle(cases)
        for name, work, mode, n in cases:
            path = args.inputs / name
            build = builds[mode]
            if work == "bgzf":
                ref = [args.tools / ("drain-" + build), path, str(n)]
            else:
                ref = [args.tools / build / "samtools", "view", "-@", str(n if n > 1 else 0),
                       "-c", "-F", "2308", "-q", "30", path]
            pair = [("blazeseq", [scan, work, mode, path, str(n)]), ("reference", ref)]
            rng.shuffle(pair)
            for reader, cmd in pair:
                start = time.perf_counter_ns()
                output = subprocess.check_output(cmd, env=env)
                elapsed = (time.perf_counter_ns() - start) / 1e9
                result = int(output.split()[0])
                if result != FILES[name][1 if work == "bgzf" else 3]:
                    raise RuntimeError(f"Unexpected result from {cmd}: {result}")
                writer.writerow([trial, name, work, reader, mode, n, elapsed, result])
                sys.stdout.flush()


if __name__ == "__main__":
    main()
