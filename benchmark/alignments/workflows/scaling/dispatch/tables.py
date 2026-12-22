"""Generate report tables without selecting a different winner per cell."""

from analyze import rows, root, key


def table(headers, data):
    return "\n".join(
        [
            "| " + " | ".join(headers) + " |",
            "|---|" + "---:|" * (len(headers) - 1),
            *["| " + " | ".join(str(x) for x in r) + " |" for r in data],
        ]
    )


def show(v):
    return f"{float(v):.3f}"


parts = [
    "# Dispatch measurements",
    "All elapsed times are median seconds for a complete file. Ratios divide the time for the previous B implementation by the candidate time. See [protocol and definitions](README.md).",
]
for h in ("i7", "xeon"):
    med = {key(r): r for r in rows(root / f"{h}.medians.csv")}
    profile = {key(r): r for r in rows(root / f"{h}.profile.csv")}
    for p in [8] if h == "i7" else [8, 12, 28]:
        parts.append("## " + ("Core i7" if h == "i7" else "Xeon") + f" · {p} cores")
        names = ["previous", "B1", "W4", "P1", "P4", "P128L", "hts", "noodles"]
        full = ["flags", "fragments", "mapq", "junctions", "hp1", "yield"]
        primary = ["flags", "mapq", "hp1"]
        parts.append(
            table(
                ["Workflow", *names],
                [[m, *[show(med[m, p, k]["wall"]) for k in names]] for m in full],
            )
        )
        parts.append("### Group size, peak memory and first alignment")
        names = [
            "previous",
            "B1",
            "B2",
            "B4",
            "B8",
            "W1",
            "W2",
            "W4",
            "W8",
            "P1",
            "P4",
            "P128",
            "P128L",
            "hts",
            "hts-matched",
            "noodles",
            "noodles-matched",
        ]
        data = []
        for k in names:
            vals = [med[m, p, k] for m in primary]
            data.append(
                [
                    k,
                    *[show(r["wall"]) for r in vals],
                    *[f"{float(r['peak_kib'])/1024:.1f}" for r in vals],
                    *[f"{float(r['first_ms']):.2f}" for r in vals],
                ]
            )
        parts.append(
            table(
                [
                    "Path",
                    "Flags s",
                    "MAPQ s",
                    "HP1 s",
                    "Flags MiB",
                    "MAPQ MiB",
                    "HP1 MiB",
                    "Flags ms",
                    "MAPQ ms",
                    "HP1 ms",
                ],
                data,
            )
        )
        parts.append("### CPU and waits")
        parts.append(
            "The normal trials provide CPU time, worker condition waits and calls that returned to an empty queue. The final four columns are from separate diagnostic passes. Peer libraries expose no internal counters in this test."
        )
        data = []
        for m in ["mapq", "hp1"]:
            for k in names:
                if (m, p, k) not in profile:
                    continue
                r = med[m, p, k]
                q = profile[m, p, k]
                data.append(
                    [
                        m + " " + k,
                        show(r["cpu"]),
                        *[
                            int(float(r[z])) if r[z] else "—"
                            for z in ("waits", "empty")
                        ],
                        int(float(q["mean_mhz"])),
                        show(q["caller_s"]),
                        show(q["other_s"]),
                        show(q["estimated_job_s"]) if q["estimated_job_s"] else "—",
                    ]
                )
        parts.append(
            table(
                [
                    "Workflow and path",
                    "CPU s",
                    "Waits",
                    "Empty",
                    "MHz",
                    "Caller s",
                    "Other threads s",
                    "Est. inflate s",
                ],
                data,
            )
        )
(root / "tables.md").write_text("\n\n".join(parts) + "\n")
