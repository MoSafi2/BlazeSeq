"""Summarize repeated samples. Profile timings come from separate serialized runs."""

import csv
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median


def groups(rows, *keys):
    samples = defaultdict(list)
    for row in rows:
        samples[tuple(row[key] for key in keys)].append(row)
    return samples.items()


def ms(rows, column):
    return median(int(row[column]) for row in rows) / 1e6


def report(folder):
    for path in sorted(folder.glob("*.csv")):
        with path.open() as handle:
            rows = list(csv.DictReader(handle))
        if not rows:
            raise ValueError(f"No measurements in {path}")
        if path.stem == "transfer":
            print("bytes pieces mode GB/s")
            for key, batch in groups(rows, "bytes", "pieces", "mode"):
                rate = median(
                    int(r["bytes"]) * int(r["loops"]) / int(r["ns"]) for r in batch
                )
                print(*key, f"{rate:.2f}")
        elif path.stem == "stream":
            print("input chunk slots ms")
            for key, batch in groups(rows, "input", "chunk", "slots"):
                print(*key, f"{ms(batch, 'ns'):.3f}")
        else:
            print(path.stem, "task layout CPU_ms GPU_ms overall_x compute_x")
            for (task,), batch in groups(rows, "task"):
                modes = {name: data for (name,), data in groups(batch, "mode")}
                cpu = ms(modes["cpu"], "wall_ns")
                for layout in ("projected", "raw"):
                    gpu = ms(modes[layout + "_double"], "wall_ns")
                    host = ms(modes[layout + "_cpu"], "kernel_ns")
                    device = ms(modes[layout + "_profile"], "kernel_ns")
                    print(task, layout, f"{cpu:.3f} {gpu:.3f} {cpu/gpu:.2f} {host/device:.2f}")


if __name__ == "__main__":
    report(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("results"))
