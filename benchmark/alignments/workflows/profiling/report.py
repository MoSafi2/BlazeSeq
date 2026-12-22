"""Generate counters, exclusive sample tables and standard interactive SVG flame graphs."""

import csv
import subprocess
from collections import Counter
from pathlib import Path

P = Path(".pixi/workflows/perf4")
OUT = Path(__file__).parent
G = P / "graphs"
G.mkdir(exist_ok=True)
modes = ["flags", "fragments", "mapq", "junctions", "hp1", "yield"]
names = {"scalar": "views", "batch": "batches"}


def counters():
    with (OUT / "counters.csv").open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            [
                "workflow",
                "traversal",
                "run",
                "cycles",
                "instructions",
                "branches",
                "branch_misses",
                "seconds",
                "cpu_seconds",
            ]
        )
        for path in sorted(P.glob("*.*.*[123].csv")):
            mode, reader, stage = path.stem.split(".")
            values = [
                line.split(",")
                for line in path.read_text().splitlines()
                if line and line[0].isdigit()
            ]
            assert len(values) == 4 and all(float(v[4]) >= 99.9 for v in values), path
            times = (
                ["", ""]
                if stage.startswith("stat")
                else path.with_suffix(".txt").read_text().splitlines()[-1].split()[:2]
            )
            writer.writerow(
                [mode, names[reader], stage, *[int(v[0]) for v in values], *times]
            )


def graphs():
    links = [
        "<!doctype html><meta charset=utf-8><title>BAM profiles</title><h1>BAM · four cores · O3 with DWARF</h1><p>Widths are fractions within each capture. Click a frame to zoom. Use Ctrl+F to search inside a graph.</p><table cellpadding=7><tr><th>Workflow<th>Instructions · views<th>Instructions · batches<th>Cycles · views<th>Cycles · batches"
    ]
    with (OUT / "samples.csv").open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            [
                "workflow",
                "traversal",
                "event",
                "thread",
                "category",
                "samples",
                "total",
                "percent",
            ]
        )
        for mode in modes + ["mapq-zero"]:
            links.append("<tr><th>" + mode)
            for event in ["instructions", "cycles"]:
                options = names if mode != "mapq-zero" else {"zero": "views"}
                for reader, label in options.items():
                    key = f"{mode.split('-')[0]}.{reader}.{event}"
                    detail = Counter()
                    with (P / (key + ".tsv")).open() as src:
                        for n, thread, group, *_ in csv.reader(src, delimiter="\t"):
                            detail[thread, group] += int(n)
                    total = sum(detail.values())
                    for (thread, group), n in detail.most_common():
                        writer.writerow(
                            [
                                mode,
                                label,
                                event,
                                thread,
                                group,
                                n,
                                total,
                                round(100 * n / total, 3),
                            ]
                        )
                    with (G / (key + ".svg")).open("w") as dst:
                        subprocess.run(
                            [
                                "perl",
                                P / "flamegraph.pl",
                                "--hash",
                                "--width",
                                "1550",
                                "--title",
                                f"{mode} / {label} / {event} / four cores",
                                "--countname",
                                "samples",
                                P / (key + ".folded"),
                            ],
                            stdout=dst,
                            check=True,
                        )
                    links.append(f'<td><a href="{key}.svg">{total:,} samples</a>')
                    if reader == "zero":
                        links.append("<td>—")
    (G / "index.html").write_text("\n".join(links) + "</table>\n")


if __name__ == "__main__":
    counters()
    graphs()
