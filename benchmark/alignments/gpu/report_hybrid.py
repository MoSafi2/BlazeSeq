"""Summarize the three hybrid experiments from their raw repeated samples."""

import csv
import sys
from pathlib import Path
from statistics import median


def load(path):
    with path.open() as handle:
        return list(csv.DictReader(handle))


def times(rows, workers, key, modes, trials):
    result = []
    for mode in range(modes):
        group = [r for r in rows if int(r["workers"]) == workers and int(r[key]) == mode]
        if len(group) != len(trials) or {r["trial"] for r in group} != trials:
            raise ValueError(f"Missing or duplicated measurements for {workers=} {mode=}")
        result.append(median(int(r["wall_ns"]) for r in group) / 1e6)
    return result


def display(values):
    return " ".join(f"{v:.2f}" for v in values)


def report(root):
    for path in sorted(root.glob("*_hybrid.csv")):
        name = path.stem.removesuffix("_hybrid")
        cpu = load(root / f"{name}_cpu.csv")
        runs = load(path)
        trials = {r["trial"] for r in runs}
        if (not trials or len({r["decoded_bytes"] for r in runs}) != 1
                or len({r["rows"] for r in cpu + runs if int(r["rows"])}) != 1):
            raise ValueError("Inconsistent inputs")
        print(name, len(trials), "trials,", runs[0]["window_bytes"], "bytes per window")
        print("workers pageable pinned sync overlap filter GC aligned CPU_filter CPU_GC CPU_aligned")
        for workers in (1, 4, 8, 16):
            device = times(runs, workers, "mode", 7, trials)
            host = times(cpu, workers, "task", 3, trials)
            print(workers, display(device), display(host))
    for path in sorted(root.glob("sweep_*.csv")):
        rows = load(path)
        print(path.stem, display(times(rows, 16, "mode", 7, {r["trial"] for r in rows})))


if __name__ == "__main__":
    report(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent / "results/hybrid")
