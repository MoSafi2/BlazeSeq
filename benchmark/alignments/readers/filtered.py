"""Repeat the supplementary-flag control from HTSlib Table S5."""

import argparse
import csv
import os
import random
import subprocess
import sys
import time
from pathlib import Path

from compare import BODY, FILES, check_file
from scaling import P, child_cpu

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("inputs", type=Path)
parser.add_argument("bin", type=Path)
parser.add_argument("--test-view", action="store_true")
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
        "allowed_cpus",
        "workers",
        "matches",
        "seconds",
        "cpu_seconds",
    ]
)
rng = random.Random(901)
for trial in range(1, 4):
    cases = [
        (name, n, reader)
        for name in BODY
        for n in (0, 16)
        for reader in (("test_view",) if args.test_view else ("sambamba", "samtools"))
    ]
    rng.shuffle(cases)
    for name, n, reader in cases:
        os.sched_setaffinity(0, {8} if n == 0 else set(P) | set(range(16, 24)))
        opts = (
            ["-t", str(n), "-F", "supplementary"]
            if reader == "sambamba"
            else ["-@", str(n), "-f", "2048"]
        )
        cmd = (
            [args.bin / reader, "-B", "-@", str(n), args.inputs / name]
            if args.test_view
            else [args.bin / reader, "view", "-c", *opts, args.inputs / name]
        )
        cpu = child_cpu()
        start = time.monotonic()
        result = subprocess.check_output(cmd, env=env, timeout=60)
        wall = time.monotonic() - start
        if result.strip() != (b"" if args.test_view else b"0"):
            raise ValueError(result)
        write(
            [
                trial,
                name,
                reader,
                n or 1,
                n,
                result.strip().decode(),
                wall,
                child_cpu() - cpu,
            ]
        )
        sys.stdout.flush()
