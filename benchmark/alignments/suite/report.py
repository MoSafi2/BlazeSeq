"""Show matched benchmark medians and candidate changes in elapsed time."""

import argparse
import json
from pathlib import Path


def cases(report):
    result = {}
    for row in report["summary"]:
        key = (
            report["hashes"][row["path"]],
            row["reader"],
            row["mode"],
            row["workers"],
        )
        if key in result:
            raise ValueError(f"Duplicate measurement {key}")
        result[key] = row
    return result


def compare(before, after):
    for k in ("cpu", "cpus", "platform"):
        if before[k] != after[k]:
            raise ValueError(f"Different {k}: {before[k]} and {after[k]}")
    old, new = cases(before), cases(after)
    if old.keys() != new.keys():
        raise ValueError("Mismatched datasets, readers, workers or workloads")
    for key, row in new.items():
        prev = old[key]
        yield row, prev["seconds"], 100 * (row["seconds"] / prev["seconds"] - 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("candidate", type=Path)
    args = parser.parse_args()
    before, after = [json.loads(p.read_text()) for p in (args.baseline, args.candidate)]
    print("file reader workload workers baseline_s candidate_s delta candidate_MAD_s")
    for row, elapsed, change in compare(before, after):
        print(
            Path(row["path"]).name,
            row["reader"],
            row["mode"],
            row["workers"],
            f'{elapsed:.5f} {row["seconds"]:.5f} {change:+.1f}% {row["mad_seconds"]:.5f}',
        )


if __name__ == "__main__":
    main()
