"""Validate the full benchmark matrix and print median wall times."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path
from statistics import median

from checked import controls
from compare import BODY, CASES, FILES, FULL

ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", type=Path, default=ROOT)
    root = parser.parse_args().directory
    timings = defaultdict(dict)
    for filename in ["native.csv", "pbsamoa.csv"]:
        with (root / filename).open() as f:
            for r in csv.DictReader(f):
                name, reader, mode = r["file"], r["reader"], r["mode"]
                key = (reader, mode, name, int(r["cpus"]))
                trial = int(r["round"])
                if trial in timings[key] or int(r["records"]) != FILES[name][2]:
                    raise ValueError(r)
                if reader not in ("pbsamoa", "sambamba"):
                    expected = FULL[name] if mode == "full" else BODY[name]
                    if int(r["aggregate"]) != expected:
                        raise ValueError(r)
                timings[key][trial] = float(r["seconds"])

    for reader, mode in CASES + [
        ("pbsamoa", m) for m in ("raw", "full", "full_no_workers")
    ]:
        medians = []
        for name in BODY:
            for n in (1, 4):
                if mode == "full_no_workers" and n == 1:
                    medians.append("—")
                    continue
                key = (reader, mode, name, n)
                runs = timings.pop(key)
                if set(runs) != {1, 2, 3} or min(runs.values()) <= 0:
                    raise ValueError(key)
                medians.append(f"{median(runs.values()):.3f}")
        print("|", reader, "|", mode, "|", " | ".join(medians), "|")
    checks = controls(root)
    for reader, mode in [
        ("htslib", "raw"),
        ("htslib", "full"),
        ("samtools", "count"),
        ("bam_count", "count"),
    ]:
        medians = []
        for name in BODY:
            for n in (1, 4):
                if reader == "bam_count" and n == 4:
                    medians.append("—")
                else:
                    medians.append(
                        f"{median(checks[reader, mode, name, n].values()):.3f}"
                    )
        print("|", reader, "|", mode, "|", " | ".join(medians), "|")
    if timings:
        raise ValueError(timings.keys())


if __name__ == "__main__":
    main()
