"""Run native BAM reader comparisons on checksum-pinned inputs (Linux)."""

import argparse
import csv
import hashlib
import itertools
import os
from pathlib import Path
import random
import re
import subprocess
import sys
import tempfile
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from run import FILES

BODY = {"chr11.bam": 2301013486, "chr20.bam": 2160637560}
FULL = {"chr11.bam": 2711801022, "chr20.bam": 2513012170}
PB_HASH = "86d86bd3f76a4a8f25233d38fb3427240481abcf33e634477166319275cf3b2d"
CASES = [
    ("blaze", "raw"),
    ("blaze", "checked"),
    ("blaze", "full"),
    ("noodles", "raw"),
    ("noodles", "full"),
    ("biod", "raw"),
    ("biod", "full"),
    ("sambamba", "count"),
]


def check_file(path, digest):
    with path.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != digest:
            raise ValueError(f"Unexpected file: {path}")


def pacbio(path, cores, cpus, exe):
    # The upstream bench also measures writing to a fixed file in TMPDIR.
    os.sched_setaffinity(0, cpus)
    workers = str(0 if cores == 1 else cores)
    with tempfile.TemporaryDirectory() as tmp:
        cmd = [
            exe,
            "bench",
            "--bgzf-threads",
            workers,
            "--decode-threads",
            workers,
            path,
        ]
        return subprocess.check_output(cmd, env=dict(os.environ, TMPDIR=tmp), text=True)


def parse_pb(log, cores):
    if "=== done ===" not in log:
        raise ValueError("Incomplete pbsamoa output")
    if cores == 1:
        labels = {"sequential_read": "raw", "record_reader(bgzf=0, decode=0)": "full"}
    else:
        labels = {
            "pipeline_raw_read(bgzf=4)": "raw",
            "record_reader(bgzf=4, decode=4)": "full",
            "record_reader(bgzf=0, decode=0)": "full_no_workers",
        }
    for label, mode in labels.items():
        match = re.search(
            "^" + re.escape(label) + r": (\d+) records, .*?([\d.]+) sec,", log, re.M
        )
        if not match:
            raise ValueError(f"Missing timing for {label}")
        yield mode, int(match[1]), float(match[2])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("tools", type=Path)
    parser.add_argument("--cpus", default="2,4,6,8")
    parser.add_argument("--rounds", default=3, type=int)
    parser.add_argument("--part", choices=["native", "pbsamoa"], required=True)
    args = parser.parse_args()
    cpus = list(map(int, args.cpus.split(",")))
    if len(cpus) != 4 or len(set(cpus)) != 4 or args.rounds < 1:
        parser.error("Choose four different CPUs and at least one round")
    for name in BODY:
        check_file(args.inputs / name, FILES[name][0])
    write = csv.writer(sys.stdout, lineterminator="\n").writerow
    write(
        ["round", "file", "reader", "mode", "cpus", "seconds", "records", "aggregate"]
    )
    if args.part == "pbsamoa":
        exe = args.tools / "pbsamoa"
        check_file(exe, PB_HASH)
        for cores, trial, name in itertools.product(
            (4, 1), range(1, args.rounds + 1), BODY
        ):
            log = pacbio(args.inputs / name, cores, cpus[-cores:], exe)
            for mode, count, seconds in parse_pb(log, cores):
                if count != FILES[name][2]:
                    raise RuntimeError(f"Wrong count: {name} {mode}")
                write([trial, name, "pbsamoa", mode, cores, seconds, count, ""])
            sys.stdout.flush()
        return

    rng = random.Random(731)
    env = dict(
        os.environ, LD_LIBRARY_PATH=str(Path(".pixi/envs/default/lib").resolve())
    )
    for trial in range(1, args.rounds + 1):
        cases = list(itertools.product(BODY, (1, 4), CASES))
        rng.shuffle(cases)
        for name, cores, (reader, mode) in cases:
            path = args.inputs / name
            exe = args.tools / reader
            os.sched_setaffinity(0, cpus[-cores:])
            if reader == "sambamba":
                cmd = [exe, "view", "-c", "-t", "0" if cores == 1 else "4", path]
            else:
                cmd = [exe, path, str(cores), mode]
            start = time.perf_counter_ns()
            output = subprocess.check_output(cmd, env=env)
            seconds = (time.perf_counter_ns() - start) / 1e9
            count, *rest = map(int, output.split())
            if count != FILES[name][2]:
                raise RuntimeError(f"Wrong count for {cmd}: {count}")
            if mode != "count":
                expected = FULL[name] if mode == "full" else BODY[name]
                if rest != [expected]:
                    raise RuntimeError(
                        f"Aggregate mismatch for {cmd}: {rest} != {expected}"
                    )
            write([trial, name, reader, mode, cores, seconds, count, *(rest or [""])])
            sys.stdout.flush()


if __name__ == "__main__":
    main()
