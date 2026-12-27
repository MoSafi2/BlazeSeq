"""Summarize file-to-device medians and the separate resident replay."""

import csv
from collections import defaultdict
from pathlib import Path
from statistics import median
import sys


def load(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def report(root):
    print(
        "sample rows members exact near512 | public tile member dense (ms) | GPU resident ms (starts)"
    )
    for file in sorted(root.glob("*.csv")):
        name = file.stem
        (profile,) = load(file.with_suffix(".profile"))
        measurements = defaultdict(dict)
        rows = profile["records"]
        sizes = set()
        for row in load(file):
            trials = measurements[row["mode"]]
            if row["records"] != rows or row["trial"] in trials:
                raise ValueError(f"Bad trial in {name}")
            sizes.add((row["bytes"], row["workers"], row["window_kib"]))
            trials[row["trial"]] = int(row["ns"]) / 1e6
        modes = ["public", "tile", "member", "dense"]
        if (
            len(sizes) != 1
            or not measurements["public"]
            or any(
                measurements[k].keys() != measurements["public"].keys() for k in modes
            )
        ):
            raise ValueError(f"Unpaired measurements in {name}")
        print(
            name,
            rows,
            profile["members"],
            profile["exact"],
            profile["within_512"],
            "|",
            *(f"{median(measurements[k].values()):.2f}" for k in modes),
            end=" |",
        )
        replay = load(file.with_suffix(".resident"))
        for k in modes[1:]:
            windows = [r for r in replay if r["mode"] == k]
            if sum(int(r["records"]) for r in windows) != int(rows):
                raise ValueError(f"Missing windows in {name}")
            elapsed = sum(int(r["ns"]) for r in windows) / 1e6
            starts = sum(int(r["starts"]) for r in windows)
            print(f" {elapsed:.3f} ({starts})", end="")
        print()


if __name__ == "__main__":
    report(
        Path(sys.argv[1])
        if len(sys.argv) > 1
        else Path(__file__).parent / "results/anchors"
    )
