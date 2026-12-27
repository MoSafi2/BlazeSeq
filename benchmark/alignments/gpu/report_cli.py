"""Fresh process times for unalignment, including accelerator initialization."""
import csv
from pathlib import Path
from statistics import median
import sys


def report(folder):
    groups = {}
    for tool in ("blazeseq", "parabricks"):
        with (folder / (tool + ".csv")).open() as handle:
            for row in csv.DictReader(handle):
                key = (row["dataset"], int(row["threads"]))
                trials = groups.setdefault(key, {}).setdefault(tool, {})
                if row["trial"] in trials:
                    raise ValueError(f"Duplicated measurement for {key}")
                trials[row["trial"]] = int(row["wall_ns"]) / 1e6
    print("dataset threads blazeseq_ms parabricks_ms ratio")
    for (name, threads), results in sorted(groups.items()):
        a, b = results["blazeseq"], results["parabricks"]
        if a.keys() != b.keys():
            raise ValueError(f"Unmatched trials for {name} {threads}")
        left, right = median(a.values()), median(b.values())
        print(name, threads, f"{left:.2f} {right:.2f} {right/left:.2f}x")


if __name__ == "__main__":
    report(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent / "results/parabricks")
