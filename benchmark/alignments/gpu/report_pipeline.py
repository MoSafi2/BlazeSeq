"""Summarize paired GPU aggregation runs, validating the sweep before reporting."""

import csv
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median


def load(path):
    samples = defaultdict(dict)
    with path.open() as stream:
        for row in csv.DictReader(stream):
            key = row["mode"], int(row["workers"]), row["framing"]
            trial = int(row["trial"])
            if trial in samples[key] or int(row["ns"]) <= 0:
                raise ValueError(f"{path}: invalid sample {key}, trial {trial}")
            samples[key][trial] = int(row["ns"]) / 1e6
    workers = sorted({w for _, w, _ in samples})
    trials = set(range(1, len(next(iter(samples.values()))) + 1))
    for mode in ("coverage", "pileup"):
        for w in workers:
            for framing in ("cpu", "gpu"):
                if set(samples[mode, w, framing]) != trials:
                    raise ValueError(
                        f"{path}: incomplete sweep at {mode} {w} {framing}"
                    )
    return workers, {k: median(v.values()) for k, v in samples.items()}


def report(folder, name, title):
    workers, current = load(folder / f"after-{name}.csv")
    previous, old = load(folder / f"before-{name}.csv")
    if previous != workers:
        raise ValueError("Mismatched worker counts")
    print(f"### {title}\n")
    print(
        "| Workers | Coverage off | On before | On now | Off / on | Pileup off | On before | On now | Off / on |"
    )
    print("|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for w in workers:
        fields = [str(w)]
        for mode in ("coverage", "pileup"):
            off = current[mode, w, "cpu"]
            before = old[mode, w, "gpu"]
            on = current[mode, w, "gpu"]
            fields.extend(
                [f"{off:.2f}", f"{before:.2f}", f"{on:.2f}", f"{off / on:.2f}×"]
            )
        print("| " + " | ".join(fields) + " |")
    print()


if __name__ == "__main__":
    root = (
        Path(sys.argv[1])
        if len(sys.argv) > 1
        else Path(__file__).parent / "results/pipeline"
    )
    report(root, "synthetic", "One million synthetic 150 bp reads")
    report(root, "atac", "Ten million ATAC records")
    report(root, "hifi", "26,297 PacBio HiFi records")
