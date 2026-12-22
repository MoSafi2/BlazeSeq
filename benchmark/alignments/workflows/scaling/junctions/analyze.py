"""Summarize medians. Keep diagnostic counters separate from elapsed-time trials."""

import csv
from collections import defaultdict
from pathlib import Path
from statistics import median

root = Path(__file__).parent
tools = ["blaze", "hts", "noodles"]
labels = [
    "Filtered scan",
    "Coordinates",
    "CIGAR walk",
    "Junction keys",
    "Map updates",
    "Direct workflow",
]


def load(filename):
    data = defaultdict(list)
    with (root / filename).open() as f:
        for row in csv.DictReader(f):
            data[int(row.get("cores", 8)), row["tool"], int(row["stage"])].append(row)
    return data


runs = load("runs.csv")
profiles = load("profile.csv")
assert len(runs) == 36 and len(profiles) == 20
for data in [runs, profiles]:
    for (p, k, i), rows in data.items():
        n = 5 if p == 8 and data is runs else 3
        assert sorted(int(row["trial"]) for row in rows) == list(range(1, n + 1))


def mid(data, p, k, i, column):
    return median(float(row[column]) for row in data[p, k, i])


def table(columns, rows):
    return "\n".join(
        [
            "| " + " | ".join(columns) + " |",
            "|---|" + "---:|" * (len(columns) - 1),
            *["| " + " | ".join(row) + " |" for row in rows],
        ]
    )


parts = [
    "# Junction scan measurements",
    "[Method and interpretation](README.md) · [Trial data](runs.csv) · [Caller perf passes](profile.csv)",
]
for p in [8, 4]:
    parts.append(f"## {p} physical cores")
    parts.append(
        "Median milliseconds. Rows 0–4 are cumulative. Row 5 repeats the application without the intermediate checksums. Scan time excludes output. Total time covers the process lifetime."
    )
    rows = []
    for k in tools:
        for i, label in enumerate(labels):
            vals = [
                mid(runs, p, k, i, c)
                for c in (
                    "scan_wall",
                    "caller_cpu",
                    "process_cpu",
                    "emit_wall",
                    "total_wall",
                )
            ]
            spread = [float(row["caller_cpu"]) for row in runs[p, k, i]]
            rows.append(
                [
                    k + " " + str(i) + " " + label,
                    *[f"{v*1000:.1f}" for v in vals],
                    f"{min(spread)*1000:.1f}–{max(spread)*1000:.1f}",
                ]
            )
    parts.append(
        table(
            [
                "Pass",
                "Wall",
                "Caller CPU",
                "Process CPU",
                "Output",
                "Total",
                "Caller range",
            ],
            rows,
        )
    )
    parts.append("### Marginal caller CPU in milliseconds")
    parts.append(
        "Differences of medians. The filtered scan is the baseline. Negative values can arise from noise and changes to generated code."
    )
    rows = []
    for i, label in enumerate(labels[:5]):
        values = []
        for k in tools:
            before = mid(runs, p, k, i - 1, "caller_cpu") if i else 0
            values.append(f"{1000*(mid(runs,p,k,i,'caller_cpu')-before):.1f}")
        rows.append([label, *values])
    parts.append(table(["Step", *tools], rows))
parts.append("## Caller-only hardware counters at eight cores")
parts.append(
    "Medians in millions of user-mode events for the entire main thread, including output. Cursor uses the same Mojo source with the CIGAR loop replaced. The final column measures only scan CPU in these separate runs."
)
rows = []
for _, k, i in sorted(profiles):
    values = [
        mid(profiles, 8, k, i, c) / 1e6
        for c in ("instructions", "cycles", "branches", "misses")
    ]
    rows.append(
        [
            k + " " + str(i) + " " + labels[i],
            *[f"{v:.2f}" for v in values],
            f"{1000*mid(profiles,8,k,i,'caller_cpu'):.1f}",
        ]
    )
parts.append(
    table(
        ["Pass", "Instructions", "Cycles", "Branches", "Branch misses", "Caller ms"],
        rows,
    )
)
(root / "tables.md").write_text("\n\n".join(parts) + "\n")

# Compare cumulative CPU without forcing small negative deltas into stacked bars.
svg = [
    '<svg xmlns="http://www.w3.org/2000/svg" width="984" height="418" viewBox="0 0 984 418" font-family="DejaVu Sans,sans-serif" fill="#192933">',
    '<rect width="100%" height="100%" fill="white"/>',
    '<text x="20" y="31" font-size="21" font-weight="bold">RNA junctions · cumulative caller CPU</text>',
    '<text x="20" y="56" font-size="14">Median seconds per file, excluding output. Each step retains the previous checks.</text>',
]
colors = ["#115999", "#af500c", "#007755"]
for index, (k, color) in enumerate(zip(["BlazeSeq", "HTSlib", "noodles"], colors)):
    x = 635 + index * 116
    svg.append(
        f'<circle cx="{x}" cy="24" r="5" fill="{color}"/><text x="{x+11}" y="29" font-size="14">{k}</text>'
    )
for index, p in enumerate([4, 8]):
    x = 90 + index * 475
    svg.append(
        f'<text x="{x}" y="93" font-size="16" font-weight="bold">{p} P cores</text>'
    )
    for n in range(7):
        y = 350 - 38 * n
        svg.append(
            f'<path d="M{x-20} {y}h400" stroke="#d8e0e5"/><text x="{x-26}" y="{y+4}" text-anchor="end" font-size="12">{.9+.2*n:.1f}</text>'
        )
    for i, name in enumerate(["Filter", "Coordinates", "CIGAR", "Keys", "Map"]):
        svg.append(
            f'<text x="{x+i*90}" y="376" font-size="12" text-anchor="middle">{name}</text>'
        )
    for k, color in zip(tools, colors):
        points = [
            (x + i * 90, 350 - 190 * (mid(runs, p, k, i, "caller_cpu") - 0.9))
            for i in range(5)
        ]
        coords = " ".join(f"{a},{b:.1f}" for a, b in points)
        svg.append(
            f'<polyline points="{coords}" fill="none" stroke="{color}" stroke-width="2.5"/>'
        )
        for a, b in points:
            svg.append(f'<circle cx="{a}" cy="{b:.1f}" r="4" fill="{color}"/>')
svg.append(
    '<text x="20" y="405" font-size="12">HTSlib already computes reference and query lengths while reading. Small decreases reflect variation and code generation.</text></svg>'
)
(root / "stages.svg").write_text("\n".join(svg) + "\n")

with (root / "control.csv").open() as f:
    control = defaultdict(list)
    for row in csv.DictReader(f):
        control[int(row["cores"]), row["tool"]].append(float(row["total_wall"]))
for p in (4, 8):
    for k in [*tools, "cursor"]:
        vals = control[p, k]
        assert len(vals) == (3 if p == 4 else 5)
        print(p, k, *[round(f(vals), 4) for f in [min, median, max]])
