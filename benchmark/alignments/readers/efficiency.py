"""Combine the two input scans within each trial, then take median rates."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path
from statistics import median

from compare import BODY, FILES


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "directory", nargs="?", type=Path, default=Path(__file__).parent
    )
    args = parser.parse_args()
    readings = defaultdict(lambda: defaultdict(dict))
    for filename in ["scaling-pbsamoa.csv", "scaling-native.csv", "controls.csv"]:
        with (args.directory / filename).open() as f:
            for r in csv.DictReader(f):
                if filename == "controls.csv" and (
                    r["reader"] != "htslib" or r["allowed_cpus"] != "8"
                ):
                    continue
                key = (
                    r["mode"],
                    r["reader"],
                    int(r["allowed_cpus"]),
                    int(r["bgzf_workers"]),
                    int(r["decode_workers"]),
                )
                samples = readings[key][int(r["trial"])]
                name = r["file"]
                if name in samples or int(r["records"]) != FILES[name][2]:
                    raise ValueError(r)
                samples[name] = float(r["seconds"]), float(r["cpu_seconds"])
    if len(readings) != 12:
        raise ValueError("Incomplete matrix")
    records = sum(FILES[name][2] for name in BODY) / 1e6
    for (mode, reader, allowed, bgzf, decode), trials in sorted(readings.items()):
        if set(trials) != {1, 2, 3}:
            raise ValueError(trials)
        results = []
        for samples in trials.values():
            if samples.keys() != BODY.keys():
                raise ValueError(samples)
            wall, cpu = map(sum, zip(*samples.values()))
            results.append(
                [
                    records / wall,
                    records / wall / allowed,
                    cpu / wall,
                    records / cpu,
                    cpu / records,
                ]
            )
        print(
            "|",
            mode,
            "|",
            reader,
            "|",
            allowed,
            "|",
            f"{bgzf}+{decode}",
            "|",
            " | ".join(f"{median(col):.3f}" for col in zip(*results)),
            "|",
        )


if __name__ == "__main__":
    main()
