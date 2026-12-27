"""Median wall times by source, CPU parallelism, GPU batch and destination."""

import csv
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median


def load(path, keys, time, scale):
    groups = defaultdict(list)
    sizes = set()
    with path.open() as handle:
        for row in csv.DictReader(handle):
            sizes.add(int(row["decoded_bytes"]))
            groups[tuple(row[k] for k in keys)].append(float(row[time]) / scale)
    if len(sizes) != 1 or len(set(map(len, groups.values()))) != 1:
        raise ValueError(f"Inconsistent measurements in {path}")
    return sizes.pop(), {k: median(v) for k, v in groups.items()}


def report(folder):
    for path in sorted(folder.glob("*_cpu.csv")):
        name = path.stem.removesuffix("_cpu")
        size, cpu = load(path, ["input", "workers"], "wall_ns", 1e6)
        other, gpu = load(
            folder / f"{name}_gpu.csv",
            ["input", "blocks_per_batch", "slots", "output"],
            "wall_ms",
            1,
        )
        if size != other or len(cpu) != 8 or len(gpu) != 24:
            raise ValueError(f"Missing or mismatched results for {name}")
        for src in ("memory", "file"):
            print(name, src, size, "bytes")
            print("CPU workers and ms", *(f"{w}={cpu[src, w]:.2f}" for w in ("1", "4", "8", "16")))
            print("GPU batch slots device_ms host_ms")
            for batch in ("64", "256", "1024"):
                for slots in ("1", "2"):
                    print(batch, slots, *(f"{gpu[src, batch, slots, dest]:.2f}"
                                          for dest in ("device", "host")))


if __name__ == "__main__":
    report(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent / "results/decode")
