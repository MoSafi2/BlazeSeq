"""Summarize two complete runs of main.mojo. All raw times are nanoseconds."""

import argparse
from pathlib import Path
from statistics import geometric_mean, median

MODES = ("single", "multi", "count", "gather")


def summarize(path: Path, details: bool) -> list[tuple[float, float]]:
    rows = [list(map(int, line.split())) for line in path.read_text().splitlines()]
    expected = {(trial, mode) for trial in range(-6, 6) for mode in range(4)}
    if len(rows) != len(expected) or {(r[0], r[1]) for r in rows} != expected:
        raise ValueError(f"{path}: incomplete or duplicate trials")
    if any(len(r) != 15 or r[2:6] != rows[0][2:6] for r in rows):
        raise ValueError(f"{path}: mismatched workers, input or sketch counts")
    workers, reads, bases, entries = rows[0][2:6]
    if details:
        print(
            f"\n{path}  {workers} workers  {reads} reads  {bases} bases  {entries} entries"
        )
        print(
            "mode   wall ms [min, max]   Mbases/s  compute ms [min, max]   peak/scratch MiB"
        )
    wall = []
    resident = []
    for mode, name in enumerate(MODES):
        times = [r[6] / 1e6 for r in rows if r[1] == mode and r[0] > 0]
        profiles = [r for r in rows if r[1] == mode and r[0] < -1]
        compute = [r[7] / 1e6 for r in profiles]
        wall.append(median(times))
        resident.append(median(compute))
        if not details:
            continue
        memory = [max(r[c] for r in profiles) / 2**20 for c in (12, 13)]
        print(
            f"{name:6} {wall[-1]:7.2f} [{min(times):.2f}, {max(times):.2f}] "
            f"{bases / wall[-1] / 1000:8.1f}  "
            f"{resident[-1]:7.2f} [{min(compute):.2f}, {max(compute):.2f}] "
            f"{memory[0]:.1f}/{memory[1]:.1f}"
        )
        if mode >= 2:
            phases = [median(r[c] for r in profiles) / 1e6 for c in (14, 8, 9, 10, 11)]
            print(
                "  stage / first / scan / final / download ms",
                " / ".join(f"{p:.2f}" for p in phases),
            )
    return [(wall[1] / wall[i], resident[1] / resident[i]) for i in (2, 3)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("short", type=Path)
    parser.add_argument("long", type=Path)
    parser.add_argument(
        "--details",
        action="store_true",
        help="Include timings, memory and the gather strategy",
    )
    args = parser.parse_args()
    short = summarize(args.short, args.details)
    long = summarize(args.long, args.details)
    for i, strategy in enumerate(("Count–scan–write", "Extract–scan–gather")):
        if i and not args.details:
            break
        print(f"\n{strategy} GPU speedup vs multicore CPU")
        print("Workload         Overall    Minimizer-only")
        means = tuple(geometric_mean(pair) for pair in zip(short[i], long[i]))
        for name, (overall, compute) in zip(
            ("Short", "Long", "Geometric mean"), (short[i], long[i], means)
        ):
            print(f"{name:14} {overall:8.2f}× {compute:15.2f}×")
