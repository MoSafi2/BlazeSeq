"""Aggregate caller-only cycle samples by emitted symbol, without inclusive stacks."""

import csv
import subprocess
from collections import Counter
from pathlib import Path

d = Path(".pixi/workflows/scaling/junctions")
with (d / "samples.csv").open("w") as stream:
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(["tool", "samples", "percent", "symbol"])
    for k in ("blaze", "cursor", "hts", "noodles"):
        report = subprocess.check_output(
            [
                "perf",
                "script",
                "-i",
                d / (k + ".data"),
                "-F",
                "ip,sym",
                "--no-demangle",
            ],
            text=True,
        )
        counts = Counter(x.split(None, 1)[1] for x in report.splitlines() if x.strip())
        assert counts.total() > 1000
        for symbol, n in counts.most_common():
            writer.writerow([k, n, round(100 * n / counts.total(), 3), symbol[:150]])
