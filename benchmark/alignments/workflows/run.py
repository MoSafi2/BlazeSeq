"""Warm full-file passes. Every table is checked against an independent reference."""

import argparse
import csv
import hashlib
import os
import random
import subprocess
import time
from pathlib import Path

CASES = (
    ("atac", "flags"),
    ("atac", "fragments"),
    ("rna", "mapq"),
    ("rna", "junctions"),
    ("ont", "hp1"),
    ("ont", "yield"),
)
READERS = ("scalar", "batch", "hts", "noodles")


def digest(lines):
    # Hash after sorting complete rows, preserving duplicates. Different hash
    # tables can legitimately emit introns in different orders.
    return hashlib.sha256(b"\n".join(sorted(lines)) + b"\n").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument(
        "--baseline", type=Path, help="previous BlazeSeq driver for paired comparisons"
    )
    parser.add_argument("--trials", type=int, default=3)
    parser.add_argument("--cpus", default="8,6,10,12")
    args = parser.parse_args()
    x = args.data
    cpus = list(map(int, args.cpus.split(",")))
    if len(cpus) != 4 or len(set(cpus)) != 4:
        parser.error("select exactly four distinct CPUs, one per physical core")
    topology = Path("/sys/devices/system/cpu")
    siblings = [topology / f"cpu{cpu}/topology/thread_siblings_list" for cpu in cpus]
    if (
        all(path.exists() for path in siblings)
        and len({path.read_text().strip() for path in siblings}) != 4
    ):
        parser.error("select four different physical cores")
    n = len(cpus)
    os.sched_setaffinity(0, cpus)
    if os.sched_getaffinity(0) != set(cpus):
        parser.error("requested CPU affinity unavailable")
    os.environ["MODULAR_NUM_THREADS"] = str(n)
    expected = {}
    for file, mode in CASES:
        ref = file + "-flags" if mode == "flags" else mode
        rows = (x / (ref + ".ref")).read_bytes().splitlines()
        assert rows, ref
        expected[mode] = digest(rows)
    groups = list(CASES)
    rng = random.Random(67)
    with args.out.open("w") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(
            [
                "trial",
                "file",
                "workflow",
                "cores",
                "reader",
                "seconds",
                "cpu_seconds",
                "peak_kib",
                "output_rows",
                "sha256",
            ]
        )
        for trial in range(1 + args.trials):
            start = time.monotonic()
            rng.shuffle(groups)
            for file, mode in groups:
                readers = list(READERS)
                if args.baseline:
                    readers.extend(["old-scalar", "old-batch"])
                rng.shuffle(readers)
                for reader in readers:
                    traversal = reader.removeprefix("old-")
                    blaze = traversal in ("scalar", "batch")
                    cmd = [
                        x / "measure",
                        args.baseline
                        if reader.startswith("old-")
                        else x / ("blaze" if blaze else reader),
                        x / (file + ".bam"),
                        mode,
                        str(n),
                    ]
                    if blaze:
                        cmd.append(traversal)
                    result = subprocess.check_output(cmd, timeout=240)
                    output, stats = result.rstrip(b"\n").rsplit(b"\n", 1)
                    wall, cpu, rss = stats.decode().split()
                    rows = output.splitlines()
                    sha = digest(rows)
                    if sha != expected[mode]:
                        (x / "failed.txt").write_bytes(output)
                        raise ValueError((cmd, sha, expected[mode]))
                    if trial:
                        writer.writerow(
                            [
                                trial,
                                file,
                                mode,
                                n,
                                reader,
                                wall,
                                cpu,
                                rss,
                                len(rows),
                                sha,
                            ]
                        )
                        out.flush()
                    print(trial, file, mode, n, reader, wall, flush=True)
            print("round", trial, round(time.monotonic() - start, 1), flush=True)


if __name__ == "__main__":
    main()
