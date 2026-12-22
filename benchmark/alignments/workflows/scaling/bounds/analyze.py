"""Verify the interleaved trial matrix and report unpaired medians by reader."""

import csv
from collections import defaultdict
from pathlib import Path
from statistics import median

root = Path(__file__).resolve().parent
workflows = ["flags", "fragments", "mapq", "junctions", "hp1", "yield"]
names = [
    "before-B",
    "after-B",
    "before-views",
    "after-views",
    "before-batches",
    "after-batches",
    "hts",
    "noodles",
]
data = defaultdict(list)
with (root / "runs.csv").open() as f:
    rows = list(csv.DictReader(f))
assert len(rows) == 312
with (root.parent / "local.csv").open() as f:
    checks = {r["workflow"]: r["sha256"] for r in csv.DictReader(f)}
for r in rows:
    m, p, k, t = r["workflow"], int(r["cores"]), r["reader"], int(r["trial"])
    assert r["sha256"] == checks[m] and k in names
    if not t:
        assert p == 8 and m in ("flags", "hp1", "junctions")
        continue
    data[p, m, k].append(r)


def mid(p, m, k, field="seconds"):
    return median(float(r[field]) for r in data[p, m, k])


def table(columns, values):
    return "\n".join(
        [
            "| " + " | ".join(columns) + " |",
            "|---|" + "---:|" * (len(columns) - 1),
            *["| " + " | ".join(row) + " |" for row in values],
        ]
    )


parts = [
    "# Rolling reader results",
    "[Method and interpretation](README.md) · [Raw data](runs.csv) · [CPU, throughput, memory and elapsed ranges](medians.csv)",
]
with (root / "medians.csv").open("w") as stream:
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(
        "cores,workflow,reader,seconds,min_s,max_s,cpu_s,peak_kib,records_s".split(",")
    )
    for p in (4, 8):
        parts.append(f"## {p} physical cores")
        parts.append(
            "Median seconds for a complete file. B denotes the dedicated producer experiment. Views and batches use the public reader."
        )
        times = []
        changes = []
        for m in workflows:
            for k in names:
                trials = data[p, m, k]
                assert sorted(int(r["trial"]) for r in trials) == [1, 2, 3], (p, m, k)
                wall = [float(r["seconds"]) for r in trials]
                writer.writerow(
                    [
                        p,
                        m,
                        k,
                        median(wall),
                        min(wall),
                        max(wall),
                        mid(p, m, k, "cpu_seconds"),
                        int(mid(p, m, k, "peak_kib")),
                        int(mid(p, m, k, "records_s")),
                    ]
                )
            times.append([m, *[f"{mid(p,m,k):.3f}" for k in names]])
            values = [m]
            for metric in ["seconds", "cpu_seconds"]:
                for k in ["B", "views", "batches"]:
                    ratio = mid(p, m, "after-" + k, metric) / mid(
                        p, m, "before-" + k, metric
                    )
                    values.append(f"{ratio-1:+.1%}")
            changes.append(values)
        parts.append(table(["Workload", *names], times))
        parts.append(
            "Change from the corresponding before build. Negative values mean less elapsed time or CPU use."
        )
        parts.append(
            table(
                [
                    "Workload",
                    "Wall B",
                    "Wall views",
                    "Wall batches",
                    "CPU B",
                    "CPU views",
                    "CPU batches",
                ],
                changes,
            )
        )
(root / "tables.md").write_text("\n\n".join(parts) + "\n")

# Compare the same topology before and after without selecting a winner per file.
svg = [
    '<svg xmlns="http://www.w3.org/2000/svg" width="1060" height="856" viewBox="0 0 1060 856" font-family="DejaVu Sans,sans-serif" fill="#192933">',
    '<rect width="100%" height="100%" fill="white"/>',
]


def text(x, y, value, size=13, weight=400, anchor="start"):
    svg.append(
        f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" font-weight="{weight}">{value}</text>'
    )


text(20, 31, "Sequential BAM · full-file elapsed time", 22, 700)
text(
    20,
    57,
    "Median seconds across three runs. Shorter is faster. Gray ticks show the same BlazeSeq path before the bounds change.",
    14,
)
labels = [
    "ATAC flags",
    "ATAC fragments",
    "RNA MAPQ",
    "RNA junctions",
    "ONT HP1",
    "ONT yield",
]
palette = ["#125f99", "#125f99", "#125f99", "#a4530d", "#15765c"]
for col, p in enumerate((4, 8)):
    x = 20 + col * 520
    text(x, 92, f"{p} physical cores", 18, 700)
    upper = max(mid(p, m, k) for k in names for m in workflows)
    scale = 324 / upper
    for i, (m, title) in enumerate(zip(workflows, labels)):
        top = 117 + i * 122
        text(x, top, title, 14, 700)
        for row, (k, label) in enumerate(
            zip(
                ["after-views", "after-batches", "after-B", "hts", "noodles"],
                ["Views", "Batches", "Producer B", "HTSlib", "noodles"],
            )
        ):
            y = top + 17 + 18 * row
            text(x, y + 4, label, 12)
            wall = mid(p, m, k)
            svg.append(
                f'<rect x="{x+89}" y="{y-5}" width="{wall*scale:.1f}" height="10" fill="{palette[row]}"/>'
            )
            if row < 3:
                mark = x + 89 + mid(p, m, k.replace("after", "before")) * scale
                svg.append(
                    f'<path d="M{mark:.1f} {y-8}v16" stroke="#42474d" stroke-width="2.5"/>'
                )
            text(x + 478, y + 4, f"{wall:.3f}", 12, 400, "end")
text(
    20,
    842,
    "Each column uses its own time scale. Producer B reserves a core for the producer. All paths aggregate on the caller.",
    13,
)
svg.append("</svg>")
(root / "elapsed.svg").write_text("\n".join(svg) + "\n")
