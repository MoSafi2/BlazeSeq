"""Summarize paired file-to-device trials."""

import csv
import statistics
import sys
from collections import defaultdict
from pathlib import Path


def report(root):
    print("sample workers MiB public_ms budget_ms gpu_ms speedup gpu_wins")
    for path in sorted(root.glob("*.csv")):
        groups = defaultdict(lambda: defaultdict(dict))
        totals = set()
        with path.open() as stream:
            for row in csv.DictReader(stream):
                key = int(row["workers"]), int(row["window_kib"])
                ns = int(row["ns"])
                target = groups[key][row["mode"]]
                if row["trial"] in target or ns <= 0:
                    raise ValueError(f"Bad trial in {path}")
                target[row["trial"]] = ns / 1e6
                totals.add((row["records"], row["bytes"]))
        if len(totals) != 1:
            raise ValueError(f"Missing or inconsistent records in {path}")
        for (workers, kib), trials in sorted(groups.items()):
            public, budget, gpu = (trials[k] for k in ("public", "budget", "gpu"))
            if not public.keys() == budget.keys() == gpu.keys():
                raise ValueError(f"Incomplete trials in {path}")
            a, b, c = (statistics.median(v.values()) for v in (public, budget, gpu))
            wins = sum(gpu[t] < public[t] for t in gpu)
            print(
                path.stem,
                workers,
                kib / 1024,
                f"{a:.2f} {b:.2f} {c:.2f} {a/c:.2f}x {wins}/{len(gpu)}",
            )


if __name__ == "__main__":
    report(
        Path(sys.argv[1])
        if len(sys.argv) > 1
        else Path(__file__).parent / "results/framing"
    )
