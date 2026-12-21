"""Validate the HTSlib, samtools and noodles controls and compare paired rates."""

import csv
from collections import defaultdict
from compare import FILES


def controls(root):
    results = defaultdict(dict)
    with (root / "controls.csv").open() as f:
        for r in csv.DictReader(f):
            key = r["reader"], r["mode"], r["file"], int(r["allowed_cpus"])
            t = int(r["trial"])
            if int(r["records"]) != FILES[r["file"]][2] or t in results[key]:
                raise ValueError(r)
            results[key][t] = float(r["seconds"])
    if len(results) != 20 or any(set(g) != {1, 2, 3} for g in results.values()):
        raise ValueError("Incomplete controls")
    return results
