"""Median paired throughput for the main runs and independent controls."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path
from statistics import median

from compare import BODY, FILES

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("directory", nargs="?", type=Path, default=Path(__file__).parent)
root = parser.parse_args().directory
times = defaultdict(lambda: defaultdict(dict))
for source in ("native", "pbsamoa", "controls", "filtered", "test-view"):
    with (root / f"{source}.csv").open() as f:
        for r in csv.DictReader(f):
            key = (
                r["reader"],
                r.get("mode", source),
                int(r.get("cpus") or r["allowed_cpus"]),
            )
            sample = times[key][int(r.get("round") or r["trial"])]
            name = r["file"]
            if name in sample or float(r["seconds"]) <= 0:
                raise ValueError(r)
            if "matches" in r and r["matches"] != (
                "" if source == "test-view" else "0"
            ):
                raise ValueError(r)
            sample[name] = float(r["seconds"])
records = sum(FILES[name][2] for name in BODY)
if len(times) != 37:
    raise ValueError(len(times))
for key, trials in sorted(times.items()):
    if set(trials) != {1, 2, 3} or any(
        t.keys() != BODY.keys() for t in trials.values()
    ):
        raise ValueError(key)
    seconds = median(sum(t.values()) for t in trials.values())
    print(*key, f"{seconds:.3f} s {records / seconds / 1e6:.3f} M records/s")
