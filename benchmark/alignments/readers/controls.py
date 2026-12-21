"""HTSlib and upstream executable cross-checks, one process at a time."""

import argparse
import csv
import os
import random
import subprocess
import sys
import time
from pathlib import Path
from compare import BODY, FILES, check_file
from scaling import child_cpu, native, P

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("inputs", type=Path)
parser.add_argument("bin", type=Path)
args = parser.parse_args()
env = dict(os.environ, LD_LIBRARY_PATH=str(Path(".pixi/envs/default/lib").resolve()))
for name in BODY:
    check_file(args.inputs / name, FILES[name][0])
write = csv.writer(sys.stdout, lineterminator="\n").writerow
write(
    [
        "trial",
        "file",
        "reader",
        "mode",
        "allowed_cpus",
        "bgzf_workers",
        "decode_workers",
        "records",
        "seconds",
        "cpu_seconds",
    ]
)
rng = random.Random(925)
for trial in range(1, 4):
    cases = [
        (name, cpus, reader)
        for name in BODY
        for cpus in (1, 4, 8)
        for reader in ("htslib", "samtools", "bam_count")
        if reader != "bam_count" or cpus == 1
    ]
    rng.shuffle(cases)
    for name, cpus, reader in cases:
        os.sched_setaffinity(0, {8} if cpus == 1 else {2, 4, 6, 8} if cpus == 4 else P)
        n = 0 if cpus == 1 else 4
        path = args.inputs / name
        exe = args.bin / reader
        if reader == "htslib":
            times = native(path, exe, n or 1)
        else:
            cmd = (
                [exe, "view", "-@", str(n), "-c", path]
                if reader == "samtools"
                else [exe, path]
            )
            cpu = child_cpu()
            start = time.monotonic()
            out = subprocess.check_output(cmd, env=env)
            wall = time.monotonic() - start
            times = {"count": (int(out), wall, child_cpu() - cpu)}
        for mode, (count, wall, cpu) in times.items():
            if count != FILES[name][2]:
                raise RuntimeError((name, count))
            write([trial, name, reader, mode, cpus, n, 0, count, wall, cpu])
            sys.stdout.flush()
