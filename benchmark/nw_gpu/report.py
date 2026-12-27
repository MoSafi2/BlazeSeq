"""Report file-to-score and resident alignment speedups against multicore CPU."""

import argparse
from pathlib import Path
from statistics import geometric_mean, median


def summarize(path: Path, details: bool) -> tuple[float, float]:
    header, *lines = path.read_text().splitlines()
    if (
        header.split()
        != "trial mode workers reads bases checksum wall_ns compute_ns".split()
    ):
        raise ValueError(f"{path}: unexpected columns")
    rows = [list(map(int, line.split())) for line in lines]
    expected = {(trial, mode) for trial in range(1, 6) for mode in range(3)}
    if len(rows) != len(expected) or any(len(row) != 8 for row in rows):
        raise ValueError(f"{path}: incomplete run")
    if {(r[0], r[1]) for r in rows} != expected:
        raise ValueError(f"{path}: missing trial or mode")
    if len({tuple(r[2:6]) for r in rows}) != 1:
        raise ValueError(f"{path}: inconsistent workers, input or scores")

    def measurement(mode: int, column: int) -> float:
        values = [r[column] / 1e6 for r in rows if r[1] == mode]
        if min(values) <= 0:
            raise ValueError(f"{path}: nonpositive timing")
        return median(values)

    cpu = measurement(0, 6), measurement(0, 7)
    gpu = measurement(1, 6), measurement(2, 7)
    if details:
        workers, reads, bases, checksum = rows[0][2:6]
        print(
            f"{path}  {workers} workers  {reads} reads  {bases} bases  checksum {checksum}"
        )
        print("       Overall ms   Alignment ms")
        for name, (wall, compute) in (("CPU", cpu), ("GPU", gpu)):
            print(f"{name} {wall:13.2f} {compute:14.2f}")
    return cpu[0] / gpu[0], cpu[1] / gpu[1]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("short", type=Path)
    parser.add_argument("long", type=Path)
    parser.add_argument(
        "--details", action="store_true", help="Include median times and input counts"
    )
    args = parser.parse_args()
    short = summarize(args.short, args.details)
    long = summarize(args.long, args.details)
    means = tuple(geometric_mean(pair) for pair in zip(short, long))
    print("Needleman–Wunsch GPU speedup vs multicore CPU")
    print("Workload         Overall    Alignment-only")
    for name, (overall, compute) in zip(
        ("Short", "Long", "Geometric mean"), (short, long, means)
    ):
        print(f"{name:14} {overall:8.2f}× {compute:15.2f}×")
