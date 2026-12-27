"""Paired BAM rewrite medians, including CPU BGZF close."""

import csv
from pathlib import Path
from statistics import median
import sys


def report(path):
    groups = {}
    counts = {}
    with path.open() as stream:
        reader = csv.DictReader(stream)
        mode = next(k for k in ("async", "buffered", "gpu") if k in reader.fieldnames)
        for row in reader:
            task, workers, trial, variant, rows, ns, size = (
                int(row[k])
                for k in ("task", "workers", "trial", mode, "rows", "ns", "bytes")
            )
            if counts.setdefault(task, (rows, size)) != (rows, size):
                raise ValueError(f"{path} inconsistent output")
            samples = groups.setdefault((task, workers, variant), {})
            if trial in samples:
                raise ValueError(f"{path} duplicate trial")
            samples[trial] = ns / 1e6
    widths = sorted({w for _, w, _ in groups})
    trials = groups[0, widths[0], 0].keys()
    if any(v.keys() != trials for v in groups.values()):
        raise ValueError(f"{path} unmatched trials")
    print(
        path.stem,
        len(trials),
        "trials.",
        {"async": "Drain/async", "buffered": "Sync/double", "gpu": "CPU/GPU"}[mode],
        "milliseconds for",
        widths,
        "workers per stage.",
    )
    for task, name in enumerate(("rewrite", "GC>=50%")):
        pairs = [
            (median(groups[task, w, 0].values()), median(groups[task, w, 1].values()))
            for w in widths
        ]
        print(
            name,
            counts[task],
            *(f"{a:.2f}/{b:.2f}" for a, b in pairs),
            f"{min(a for a,_ in pairs)/min(b for _,b in pairs):.3f}x",
        )


if __name__ == "__main__":
    root = (
        Path(sys.argv[1])
        if len(sys.argv) > 1
        else Path(__file__).parent / "results/rewrite"
    )
    for path in sorted(root.glob("*.csv")):
        report(path)
