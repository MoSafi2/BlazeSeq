"""Summarize paired gather runs. Worker zero denotes resident input."""

import csv
from pathlib import Path
from statistics import median
import sys


def report(path):
    groups = {}
    counts = {}
    workers = (0, 1, 4, 8, 16)
    with path.open() as stream:
        for row in csv.DictReader(stream):
            task = int(row["task"])
            extent = tuple(int(row[x]) for x in ("input", "rows", "bytes", "chunks"))
            if counts.setdefault(task, extent) != extent:
                raise ValueError(f"{path} inconsistent output")
            key = task, int(row["workers"]), int(row["gpu"])
            trial = int(row["trial"])
            samples = groups.setdefault(key, {})
            if trial in samples:
                raise ValueError(f"{path} duplicate trial")
            samples[trial] = int(row["ns"]) / 1e6
    trials = groups[0, 0, 0].keys()
    if any(v.keys() != trials for v in groups.values()):
        raise ValueError(f"{path} unmatched trials")
    print(
        path.stem,
        len(trials),
        "trials. CPU/GPU ms for resident, 1, 4, 8, 16 workers. Resident and best file speedups.",
    )
    for task, name in enumerate(("all", "quarter", "reverse")):
        pairs = [
            (median(groups[task, w, 0].values()), median(groups[task, w, 1].values()))
            for w in workers
        ]
        print(
            name,
            counts[task],
            *(f"{a:.3f}/{b:.3f}" for a, b in pairs),
            f"{pairs[0][0]/pairs[0][1]:.2f}x",
            f"{min(a for a,_ in pairs[1:])/min(b for _,b in pairs[1:]):.2f}x",
        )


if __name__ == "__main__":
    root = (
        Path(sys.argv[1])
        if len(sys.argv) > 1
        else Path(__file__).parent / "results/gather"
    )
    for path in sorted(root.glob("*.csv")):
        report(path)
