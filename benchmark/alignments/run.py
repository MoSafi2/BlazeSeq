"""Run from the repo root. See README.md for the two samtools builds."""

import argparse
import csv
import hashlib
import itertools
import os
from pathlib import Path
import random
import subprocess
import sys
import time

# Compressed SHA-256, decoded bytes, records, filtered count.
FILES = {
    "chr11.bam": (
        "718f74b48fd739c9305bbf6c3d4b29ef3c9d62fcb1c16eaae61dbfd0c5db60d5",
        2326684145,
        6412020,
        6086595,
    ),
    "chr20.bam": (
        "b02eaac7eb38a9b9d2c0b99c61c80326df1cf9406e92f861417afcc675cc420c",
        2184537466,
        5969626,
        5623423,
    ),
}


def verify(args):
    lib = Path(".pixi/envs/default/lib").absolute()
    env = dict(os.environ, LD_LIBRARY_PATH=str(lib))
    builds = {"libdeflate": "standard", "zlib": "matched"}
    for mode, build in builds.items():
        for exe in (args.tools / build / "samtools", args.tools / ("drain-" + build)):
            deps = subprocess.check_output(["ldd", exe], text=True, env=env)
            if (
                str(lib / "libz.so.1") not in deps
                or (mode == "libdeflate" and str(lib / "libdeflate.so.0") not in deps)
                or (mode == "zlib" and "libdeflate" in deps)
            ):
                raise RuntimeError(f"Check {exe} dependencies: {deps}")
    for name, (digest, *_) in FILES.items():
        with (args.inputs / name).open("rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != digest:
                raise ValueError(f"Unexpected input: {name}")
    return env, builds


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("tools", type=Path)
    parser.add_argument("--cpu", type=int, default=8)
    parser.add_argument("--rounds", type=int, default=3)
    args = parser.parse_args()
    os.sched_setaffinity(0, {args.cpu})
    env, builds = verify(args)

    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        ["round", "file", "workload", "reader", "backend", "seconds", "result"]
    )
    rng = random.Random(631)
    pairs = list(itertools.product(FILES, ("bgzf", "bam"), ("blazeseq", "reference")))
    for trial in range(args.rounds):
        rng.shuffle(pairs)
        for i, (name, work, reader) in enumerate(pairs):
            path = args.inputs / name
            modes = list(builds)
            if (trial + i) % 2:
                modes.reverse()
            for mode in modes:
                if reader == "blazeseq":
                    cmd = [
                        "pixi",
                        "run",
                        "mojo",
                        "run",
                        "--Werror",
                        "-I",
                        ".",
                        "benchmark/alignments/scan.mojo",
                        work,
                        mode,
                        path,
                    ]
                    result, ns = map(int, subprocess.check_output(cmd).split())
                else:
                    build = builds[mode]
                    if work == "bgzf":
                        cmd = [args.tools / ("drain-" + build), path]
                    else:
                        cmd = [
                            args.tools / build / "samtools",
                            "view",
                            "-@",
                            "0",
                            "-c",
                            "-F",
                            "2308",
                            "-q",
                            "30",
                            path,
                        ]
                    start = time.perf_counter_ns()
                    result = int(subprocess.check_output(cmd, env=env))
                    ns = time.perf_counter_ns() - start
                expected = FILES[name][1 if work == "bgzf" else 3]
                if result != expected:
                    raise RuntimeError(f"{cmd}: {result} != {expected}")
                writer.writerow([trial + 1, name, work, reader, mode, ns / 1e9, result])
                sys.stdout.flush()


if __name__ == "__main__":
    main()
