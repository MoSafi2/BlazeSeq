"""Summarize matched file-to-device trials in milliseconds."""
import csv
from pathlib import Path
from statistics import median
import sys


def report(folder):
    print("input workers batches cpu staged barrier owned reuse staged/reuse barrier/reuse")
    for path in sorted(folder.glob("*.csv")):
        groups = {}
        sizes = set()
        with path.open() as stream:
            for row in csv.DictReader(stream):
                sizes.add((row["records"], row["bytes"]))
                modes = groups.setdefault(int(row["workers"]), [{} for _ in range(5)])
                samples = modes[int(row["mode"])]
                if row["trial"] in samples:
                    raise ValueError(f"{path} duplicate sample")
                samples[row["trial"]] = (int(row["wall_ns"])/1e6, int(row["batches"]))
        if len(sizes) != 1:
            raise ValueError(f"{path} inconsistent records or bytes")
        for workers, modes in sorted(groups.items()):
            if any(m.keys() != modes[0].keys() for m in modes):
                raise ValueError(f"{path} unmatched trials")
            times = [median(t for t, _ in m.values()) for m in modes]
            batches = {b for m in modes[2:] for _, b in m.values()}
            if len(batches) != 1:
                raise ValueError(f"{path} different coalesced batch counts")
            print(path.stem, workers, batches.pop(), *(f"{t:.2f}" for t in times),
                  f"{times[1]/times[4]:.2f}x", f"{times[2]/times[4]:.2f}x")


if __name__ == "__main__":
    report(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent / "results/upload")
