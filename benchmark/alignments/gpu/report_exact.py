"""Summarize paired exact-framing trials."""

import csv
import sys
from pathlib import Path
from statistics import median


def report(root):
    modes = ["public", "tile", "serial_gpu", "every1", "every32"]
    print("sample records workers KiB", *modes, "(ms)")
    for file in sorted(root.glob("*.csv")):
        with file.open() as stream:
            rows = list(csv.DictReader(stream))
        (spec,) = {
            (r["records"], r["workers"], r["window_kib"], r["bytes"]) for r in rows
        }
        samples = []
        for mode in modes:
            subset = [r for r in rows if r["mode"] == mode]
            if sorted(int(r["trial"]) for r in subset) != list(
                range(1, len(rows) // len(modes) + 1)
            ):
                raise ValueError(f"Unpaired measurements in {file}")
            samples.append(f"{median(int(r['ns']) for r in subset) / 1e6:.2f}")
        print(file.stem, *spec[:3], *samples)


if __name__ == "__main__":
    report(
        Path(sys.argv[1])
        if len(sys.argv) > 1
        else Path(__file__).parent / "results/exact"
    )
