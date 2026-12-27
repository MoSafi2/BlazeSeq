"""Summarize two complete runs of main.mojo. All raw times are nanoseconds."""

import argparse
from pathlib import Path
from statistics import geometric_mean, median

MODES = ("single", "multi", "count", "gather")


def summarize(path: Path) -> list[float]:
    rows = [list(map(int, line.split())) for line in path.read_text().splitlines()]
    expected = {(trial, mode) for trial in range(-6, 6) for mode in range(4)}
    if len(rows) != len(expected) or {(r[0], r[1]) for r in rows} != expected:
        raise ValueError(f"{path}: incomplete or duplicate trials")
    if any(len(r) != 15 or r[2:6] != rows[0][2:6] for r in rows):
        raise ValueError(f"{path}: mismatched workers, input or sketch counts")
    workers, reads, bases, entries = rows[0][2:6]
    print(
        f"\n{path}  {workers} workers  {reads} reads  {bases} bases  {entries} entries"
    )
    print(
        "mode   wall ms [min, max]   Mbases/s  compute ms [min, max]   peak/scratch MiB"
    )
    wall = []
    for mode, name in enumerate(MODES):
        times = [r[6] / 1e6 for r in rows if r[1] == mode and r[0] > 0]
        profiles = [r for r in rows if r[1] == mode and r[0] < -1]
        compute = [r[7] / 1e6 for r in profiles]
        wall.append(median(times))
        memory = [max(r[c] for r in profiles) / 2**20 for c in (12, 13)]
        print(
            f"{name:6} {wall[-1]:7.2f} [{min(times):.2f}, {max(times):.2f}] "
            f"{bases / wall[-1] / 1000:8.1f}  "
            f"{median(compute):7.2f} [{min(compute):.2f}, {max(compute):.2f}] "
            f"{memory[0]:.1f}/{memory[1]:.1f}"
        )
        if mode >= 2:
            phases = [median(r[c] for r in profiles) / 1e6 for c in (14, 8, 9, 10, 11)]
            print(
                "  stage / first / scan / final / download ms",
                " / ".join(f"{p:.2f}" for p in phases),
            )
            print(
                f"  vs single {wall[0]/wall[-1]:.2f}x, vs multi {wall[1]/wall[-1]:.2f}x"
            )
    return [wall[1] / time for time in wall[2:]]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("short", type=Path)
    parser.add_argument("long", type=Path)
    args = parser.parse_args()
    pairs = zip(summarize(args.short), summarize(args.long))
    for mode, values in zip(MODES[2:], pairs):
        print(f"{mode} geometric mean vs multicore: {geometric_mean(values):.3f}x")
