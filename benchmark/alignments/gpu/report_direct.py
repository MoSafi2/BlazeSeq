"""Report paired BGZF preparation trials. Speedups compare medians."""

import csv
import sys
from pathlib import Path
from statistics import median


def report(path):
    with path.open() as handle:
        rows = list(csv.DictReader(handle))
    if len({(r["blocks"], r["compressed_bytes"], r["decoded_bytes"]) for r in rows}) != 1:
        raise ValueError(f"Inconsistent byte or block counts in {path}")
    trials = {r["trial"] for r in rows}
    print(path.stem, len(trials), "trials")
    print("input slots output prep batches wall_ms speedup wins stage_ms upload_ms parse_ms")
    for source in ("file", "memory"):
        for slots in ("2", "1"):
            for dest in ("device", "host"):
                for mode in ("host", "host8", "gpu8", "gpu16", "gpu24"):
                    group = [r for r in rows if (r["input"], r["slots"], r["output"], r["prep"])
                             == (source, slots, dest, mode)]
                    wall = {r["trial"]: float(r["wall_ms"]) for r in group}
                    if wall.keys() != trials or len(group) != len(trials):
                        raise ValueError(f"Incomplete or duplicated measurements in {path}")
                    if mode == "host":
                        baseline = wall
                    if mode == "host8":
                        matched = wall
                        batches = {r["batches"] for r in group}
                    if mode == "gpu8" and {r["batches"] for r in group} != batches:
                        raise ValueError("Mismatched 8 MiB batch counts")
                    ms = median(wall.values())
                    wins = sum(wall[t] < baseline[t] for t in trials)
                    times = [median(float(r[k]) for r in group)
                             for k in ("host_stage_ms", "upload_ms", "parse_reply_ms")]
                    print(source, slots, dest, mode, group[0]["batches"], f"{ms:.2f}",
                          f"{median(baseline.values())/ms:.3f}", wins,
                          *(f"{v:.2f}" for v in times))
                    if mode == "gpu8":
                        paired = sum(wall[t] < matched[t] for t in trials)
                        print(f"  vs host8 {median(matched.values()) / ms:.3f}x, {paired}/{len(trials)} wins")


if __name__ == "__main__":
    root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent / "results/direct"
    for path in sorted(root.glob("*.csv")):
        report(path)
