"""Warm-file whole-process scans with per-child CPU and RSS on Linux."""

import argparse
import json
import os
import platform
import random
import statistics
import subprocess
from pathlib import Path
from common import BIN, DATA, READERS, command, digest, metadata, save


def measure(cmd):
    count, total, elapsed, cpu, rss = subprocess.check_output(
        [BIN / "measure", *cmd]
    ).split()
    count, wall = int(count), float(elapsed)
    return dict(
        records=count,
        total=int(total),
        seconds=wall,
        cpu_seconds=float(cpu),
        rss_mib=int(rss) / 1024,
        records_s=count / wall,
    )


def summarize(trials):
    result = []
    keys = ("path", "mode", "workers", "reader")
    for group in sorted({tuple(t[k] for k in keys) for t in trials}):
        rows = [t for t in trials if tuple(t[k] for k in keys) == group]
        med = {
            k: statistics.median(t[k] for t in rows)
            for k in ("seconds", "cpu_seconds", "rss_mib", "records_s", "input_mib_s")
        }
        mad = statistics.median(abs(t["seconds"] - med["seconds"]) for t in rows)
        result.append(dict(zip(keys, group), **med, mad_seconds=mad))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "paths",
        type=Path,
        nargs="*",
        default=[
            DATA / "synthetic.sam",
            DATA / "synthetic.bam",
            DATA / "synthetic.sam.bgz",
        ],
    )
    parser.add_argument("--workers", type=int, nargs="+", default=[1])
    parser.add_argument("--trials", type=int, default=7)
    parser.add_argument("--warmups", type=int, default=2)
    parser.add_argument("--seed", type=int, default=67)
    parser.add_argument("--cpus", help="Linux affinity, e.g. 2,4,6,8")
    parser.add_argument(
        "--workload",
        choices=["scan", "filter", "full"],
        nargs="+",
        default=["scan", "filter", "full"],
    )
    parser.add_argument("--out", type=Path, default=BIN / "benchmark.json")
    args = parser.parse_args()
    if (
        platform.system() != "Linux"
        or min(args.workers + [args.trials, args.warmups]) < 1
    ):
        parser.error("Linux and positive worker, warmup and trial counts required")
    if args.cpus:
        os.sched_setaffinity(0, set(map(int, args.cpus.split(","))))
    info = dict(
        build=metadata(),
        parameters=vars(args),
        platform=platform.platform(),
        cpus=sorted(os.sched_getaffinity(0)),
        cpu=next(
            (
                v.split(":", 1)[1].strip()
                for v in Path("/proc/cpuinfo").read_text().splitlines()
                if v.startswith("model name")
            ),
            platform.machine(),
        ),
        hashes={str(p): digest(p) for p in args.paths},
        trials=[],
    )
    manifest_path = DATA / "manifest.json"
    if manifest_path.exists():
        manifest = json.loads(manifest_path.read_text())
        for path in args.paths:
            if (
                path.resolve().parent == DATA.resolve()
                and path.name in manifest["files"]
            ):
                if info["hashes"][str(path)] != manifest["files"][path.name]:
                    raise ValueError(f"{path} differs from its manifest")
                info["synthetic"] = manifest
    cases = [
        (p, m, w, r)
        for p in args.paths
        for m in args.workload
        for w in args.workers
        if w == 1 or p.suffix != ".sam"
        for r in READERS
    ]
    if not cases:
        parser.error("Plain SAM requires workers=1")
    expected = {}
    counts = {}
    rng = random.Random(args.seed)
    for trial in range(-args.warmups, args.trials):
        rng.shuffle(cases)
        for path, mode, workers, reader in cases:
            row = measure(command(reader, path, mode, workers))
            value = row["records"], row["total"]
            if (
                path.resolve().parent == DATA.resolve()
                and "synthetic" in info
                and path.name in info["synthetic"]["files"]
            ):
                counts[path] = info["synthetic"]["parameters"]["records"]
            if counts.setdefault(path, value[0]) != value[0]:
                raise ValueError(
                    f"{reader} {path} {mode}: expected {counts[path]} records, got {value[0]}"
                )
            if not value[0] or expected.setdefault((path, mode), value) != value:
                raise ValueError(
                    f"{reader} {path} {mode}: {value} disagrees with {expected.get((path,mode))}"
                )
            if trial >= 0:
                info["trials"].append(
                    dict(
                        row,
                        trial=trial,
                        path=str(path),
                        mode=mode,
                        workers=workers,
                        reader=reader,
                        input_mib_s=path.stat().st_size / 2**20 / row["seconds"],
                    )
                )
    info["summary"] = summarize(info["trials"])
    save(args.out, info)
    for row in info["summary"]:
        print(
            "{path} {mode:6} {workers} {reader:8} {seconds:.4f} s  {records_s:,.0f} records/s  {rss_mib:.1f} MiB".format(
                **row
            )
        )


if __name__ == "__main__":
    main()
