"""Report file-to-result medians and resident CPU and device timings."""

from pathlib import Path
from statistics import median
import csv
import sys


def report(path):
    groups = {}
    counts = set()
    with path.open() as stream:
        for row in csv.DictReader(stream):
            key = int(row["task"]), row["path"], int(row["workers"])
            trials = groups.setdefault(key, {})
            trial = int(row["trial"])
            if trial in trials:
                raise ValueError(f"{path} duplicate trial")
            trials[trial] = int(row["ns"]) / 1e6
            counts.add(int(row["records"]))
    if len(counts) != 1 or 0 in counts:
        raise ValueError(f"{path} inconsistent record counts")
    expected = groups[0, "resident_cpu", 1].keys()
    if any(v.keys() != expected for v in groups.values()):
        raise ValueError(f"{path} unmatched trials")
    print(path.stem, counts.pop(), "records,", len(expected), "trials (ms)")
    print(
        "workload  resident_cpu/gpu  file_cpu/gpu at 1,4,8,16 workers  best_cpu/best_gpu"
    )
    for task, name in enumerate(("filter", "gc", "aligned", "quality", "NM")):
        cpu = median(groups[task, "resident_cpu", 1].values())
        gpu = median(groups[task, "resident_gpu", 0].values())
        pairs = [
            (
                median(groups[task, "cpu", w].values()),
                median(groups[task, "gpu", w].values()),
            )
            for w in (1, 4, 8, 16)
        ]
        best = min(a for a, _ in pairs) / min(b for _, b in pairs)
        print(
            name,
            f"{cpu:.3f}/{gpu:.3f}",
            *(f"{a:.2f}/{b:.2f}" for a, b in pairs),
            f"{best:.2f}x",
        )


if __name__ == "__main__":
    root = (
        Path(sys.argv[1])
        if len(sys.argv) > 1
        else Path(__file__).parent / "results/fields"
    )
    for path in sorted(root.glob("*.csv")):
        report(path)
