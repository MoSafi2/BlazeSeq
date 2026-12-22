"""Checked scaling series with one common CPU affinity mask per budget."""

import argparse
import csv
import hashlib
import os
import random
import subprocess
from pathlib import Path

CASES = {
    "flags": "atac",
    "fragments": "atac",
    "mapq": "rna",
    "junctions": "rna",
    "hp1": "ont",
    "yield": "ont",
}
RECORDS = dict(atac=30130250, rna=64428797, ont=678277)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--cpus", default="8,6,10,12,2,4,14,0")
    parser.add_argument("--cores", type=int, nargs="+", default=[4, 6, 8])
    parser.add_argument("--trials", type=int, default=3)
    parser.add_argument("--pmu", default="cpu_core")
    args = parser.parse_args()
    d = args.data.resolve()
    cpus = list(map(int, args.cpus.split(",")))
    assert min(args.cores) >= 4 and max(args.cores) <= len(cpus)
    assert set(cpus) <= os.sched_getaffinity(0)
    assert len(
        {
            Path(
                f"/sys/devices/system/cpu/cpu{i}/topology/thread_siblings_list"
            ).read_text()
            for i in cpus
        }
    ) == len(cpus)
    os.environ.pop("MODULAR_THREAD_BUSY_WAIT_US", None)
    events = ["cycles", "instructions", "cache-references", "cache-misses"]
    event_list = ",".join(f"{args.pmu}/{e}/u" for e in events)
    rng = random.Random(67)
    groups = [(m, n) for m in CASES for n in args.cores]

    def digest(b):
        return hashlib.sha256(b"\n".join(sorted(b.splitlines())) + b"\n").hexdigest()

    refs = {
        m: digest((d / (("atac-flags" if m == "flags" else m) + ".ref")).read_bytes())
        for m in CASES
    }
    with args.output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            "trial,workflow,cores,reader,seconds,cpu_seconds,peak_kib,records_s,cycles,instructions,cache_refs,cache_misses,sha256".split(
                ","
            )
        )
        for t in range(args.trials + 1):
            rng.shuffle(groups)
            for m, n in groups:
                if not t and n != min(args.cores):
                    continue
                os.sched_setaffinity(0, cpus[:n])
                assert os.sched_getaffinity(0) == set(cpus[:n])
                os.environ["MODULAR_NUM_THREADS"] = str(n)
                readers = ["views", "batches", "hts", "noodles"]
                rng.shuffle(readers)
                for name in readers:
                    mojo = name in ("views", "batches")
                    cmd = [
                        d / "measure",
                        d / ("blaze" if mojo else name),
                        d / (CASES[m] + ".bam"),
                        m,
                        str(n),
                    ]
                    if mojo:
                        cmd.append("scalar" if name == "views" else "batch")
                    if args.pmu != "none":
                        cmd = ["perf", "stat", "-x,", "-e", event_list, "--", *cmd]
                    run = subprocess.run(cmd, capture_output=True, timeout=240)
                    if run.returncode:
                        raise RuntimeError((cmd, run.stderr[:1024]))
                    output, stats = run.stdout.rstrip(b"\n").rsplit(b"\n", 1)
                    wall, cpu, rss = stats.decode().split()
                    assert digest(output) == refs[m], (m, name)
                    counts = [""] * 4
                    if args.pmu != "none":
                        rows = [
                            line.split(",")
                            for line in run.stderr.decode().splitlines()
                            if line and line[0].isdigit()
                        ]
                        assert len(rows) == 4 and all(
                            float(v[4]) >= 99 for v in rows
                        ), rows
                        counts = [int(v[0]) for v in rows]
                    if t:
                        writer.writerow(
                            [
                                t,
                                m,
                                n,
                                name,
                                wall,
                                cpu,
                                rss,
                                round(RECORDS[CASES[m]] / float(wall)),
                                *counts,
                                refs[m],
                            ]
                        )
                        stream.flush()
                    print(t, m, n, name, wall, flush=True)


if __name__ == "__main__":
    main()
