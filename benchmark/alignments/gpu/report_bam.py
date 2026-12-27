"""Report file-to-host-result medians and CPU/GPU ratios."""

import csv
import sys
from pathlib import Path
from statistics import median


def load(path):
    with path.open() as handle:
        return list(csv.DictReader(handle))


def report(root):
    for path in sorted(root.glob("*_cpu.csv")):
        name = path.stem.removesuffix("_cpu")
        cpu = load(path)
        gpu = load(root / f"{name}_gpu.csv")
        startup = load(root / f"{name}_startup.csv")[0]
        if len({r["rows"] for r in cpu + gpu}) != 1:
            raise ValueError(f"{name} row counts disagree")
        print(name, gpu[0]["rows"], "rows, first filter including setup (ms)", startup["total_ms"])
        print("task CPU1 CPU4 CPU8 CPU16 GPU decode frame compute+return speedups")
        for task, label in enumerate(("filter", "GC", "aligned")):
            runs = [r for r in gpu if int(r["task"]) == task]
            trials = {r["trial"] for r in runs}
            if not trials or len(trials) != len(runs):
                raise ValueError("Missing or repeated GPU trial")
            times = []
            for workers in (1, 4, 8, 16):
                group = [r for r in cpu if int(r["task"]) == task and int(r["workers"]) == workers]
                if len(group) != len(trials) or {r["trial"] for r in group} != trials:
                    raise ValueError("Inconsistent CPU trials")
                times.append(median(int(r["wall_ns"]) for r in group) / 1e6)
            device = [median(float(r[k]) for r in runs) for k in
                      ("wall_ms", "decode_ms", "frame_ms", "compute_return_ms")]
            print(label, *(f"{v:.2f}" for v in times + device),
                  *(f"{v/device[0]:.2f}x" for v in times))


if __name__ == "__main__":
    report(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent / "results/bam")
