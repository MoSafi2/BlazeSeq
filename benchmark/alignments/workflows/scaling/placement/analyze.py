"""Validate the Xeon matrices and calculate median timings and pool CPU totals."""

import csv
from collections import defaultdict
from pathlib import Path
from statistics import median
import itertools

root = Path(__file__).parent


def read(name):
    with (root / name).open() as f:
        return list(csv.DictReader(f))


def med(rows, k):
    return median(float(r[k]) for r in rows)


def expected():
    for m in ["mapq", "hp1"]:
        for p, n in [(4, 4), (8, 8), (12, 12), (28, 28), (28, 8)]:
            yield "cpu", m, p, n, "prefix", "probe"
        for n in (8, 12, 28):
            yield "pool", m, 28, n, "prefix", "A"
    for m, p, k in itertools.product(
        ["flags", "fragments", "mapq", "junctions", "hp1", "yield"], [8, 12, 28], "ABC"
    ):
        yield "placement", m, p, p, "prefix", k
    for m, k, layout in itertools.product(
        ["mapq", "junctions", "hp1"], "ABC", ["prefix", "socket1", "split"]
    ):
        yield "socket", m, 12, 12, layout, k


def analyze():
    groups = defaultdict(list)
    for r in read("timings.csv"):
        key = (
            r["phase"],
            r["workflow"],
            int(r["cores"]),
            int(r["workers"]),
            r["layout"],
            r["path"],
        )
        groups[key].append(r)
    assert set(groups) == set(expected())
    cols = "seconds cpu_seconds peak_kib user_s system_s voluntary involuntary block_in".split()
    with (root / "medians.csv").open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            ["phase", "workflow", "cores", "workers", "layout", "path", *cols, "spread"]
        )
        for key in expected():
            rows = groups[key]
            assert sorted(int(r["trial"]) for r in rows) == (
                [1] if key[0] == "cpu" else [1, 2, 3]
            )
            ts = [float(r["seconds"]) for r in rows]
            w.writerow(
                [
                    *key,
                    *[round(med(rows, k), 6) for k in cols],
                    round(max(ts) / min(ts) - 1, 4),
                ]
            )
    workers = defaultdict(list)
    for r in read("threads.csv"):
        workers[r["workflow"], int(r["cores"]), int(r["workers"])].append(r)
    with (root / "cpu.csv").open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            "workflow,cores,workers,caller_s,worker_s,worker_job_s,worker_wait_cpu_s,worker_lock_cpu_s,worker_signal_cpu_s,worker_other_s,worker_waits,empty_returns,caller_jobs,caller_waits,untracked_s".split(
                ","
            )
        )
        for phase, m, p, n, layout, k in expected():
            if phase != "cpu":
                continue
            entries = workers[m, p, n]
            (caller,) = [r for r in entries if r["caller"] == "1"]
            bg = [r for r in entries if r["caller"] == "0"]
            assert (
                len(bg) == n - 1
                and sum(int(r["jobs"]) for r in entries)
                == {"mapq": 253095, "hp1": 65333}[m]
            )

            def total(key):
                return sum(int(r[key]) for r in bg)

            c = int(caller["cpu_ns"]) / 1e9
            b = total("cpu_ns") / 1e9
            parts = [
                total(name) / 1e9
                for name in ["job_ns", "wait_cpu_ns", "lock_cpu_ns", "signal_cpu_ns"]
            ]
            elapsed = float(groups[phase, m, p, n, layout, k][0]["cpu_seconds"])
            w.writerow(
                [
                    m,
                    p,
                    n,
                    *[round(x, 6) for x in [c, b, *parts, b - sum(parts)]],
                    total("waits"),
                    total("empty_returns"),
                    caller["jobs"],
                    caller["waits"],
                    round(elapsed - c - b, 6),
                ]
            )


if __name__ == "__main__":
    analyze()
