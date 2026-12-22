"""Generate compact comparison tables from the checked trial matrix."""

from analyze import read
from pathlib import Path
from statistics import median


def table(headers, groups):
    return "\n".join(
        [
            "| " + " | ".join(headers) + " |",
            "|---|" + "---:|" * (len(headers) - 1),
            *["| " + " | ".join(str(x) for x in row) + " |" for row in groups],
        ]
    )


def results():
    rows = read("medians.csv")
    samples = read("scheduler.csv")
    assert len(samples) == 10 and {
        (r["workflow"], r["cores"], r["workers"]) for r in samples
    } == {
        (r["workflow"], r["cores"], r["workers"]) for r in rows if r["phase"] == "cpu"
    }
    cpu = read("cpu.csv")

    def select(phase, m, p, k, layout="prefix"):
        (entry,) = [
            r
            for r in rows
            if r["phase"] == phase
            and r["workflow"] == m
            and int(r["cores"]) == p
            and r["path"] == k
            and r["layout"] == layout
        ]
        return float(entry["seconds"])

    def fmt(x):
        return f"{float(x):.3f}"

    parts = [
        "# Dual Xeon measurements",
        "All times are seconds. CPU columns sum service across threads. Placement, pool and socket tables use medians of three trials.",
        "## Reader CPU, one external sample per configuration",
    ]
    parts.append(
        table(
            [
                "Workload",
                "Cores",
                "Budget",
                "Wall",
                "Caller CPU",
                "Other CPU",
                "Other switches",
            ],
            [
                (
                    r["workflow"],
                    r["cores"],
                    r["workers"],
                    fmt(r["wall_s"]),
                    fmt(r["caller_s"]),
                    fmt(r["worker_s"]),
                    r["worker_switches"],
                )
                for r in samples
            ],
        )
    )
    parts.append("## Instrumented background worker CPU, one pass")
    parts.append(
        table(
            [
                "Workload",
                "Cores",
                "Budget",
                "Total",
                "Jobs",
                "Condition wait",
                "Mutex lock",
                "Signal",
                "Other",
                "Waits",
                "Empty returns",
            ],
            [
                (
                    r["workflow"],
                    r["cores"],
                    r["workers"],
                    *[
                        fmt(r[k])
                        for k in [
                            "worker_s",
                            "worker_job_s",
                            "worker_wait_cpu_s",
                            "worker_lock_cpu_s",
                            "worker_signal_cpu_s",
                            "worker_other_s",
                        ]
                    ],
                    r["worker_waits"],
                    r["empty_returns"],
                )
                for r in cpu
            ],
        )
    )
    parts.append("## Fixed 28-core affinity, varying reader budget")
    parts.append(
        table(
            [
                "Workload",
                "Budget",
                "Wall",
                "CPU",
                "User",
                "System",
                "Voluntary switches",
                "Input blocks",
            ],
            [
                (
                    r["workflow"],
                    r["workers"],
                    *[
                        fmt(r[k])
                        for k in ["seconds", "cpu_seconds", "user_s", "system_s"]
                    ],
                    int(float(r["voluntary"])),
                    int(float(r["block_in"])),
                )
                for r in rows
                if r["phase"] == "pool"
            ],
        )
    )
    parts.append("## Placement comparison")
    data = []
    for m in ["flags", "fragments", "mapq", "junctions", "hp1", "yield"]:
        for p in (8, 12, 28):
            times = [select("placement", m, p, k) for k in "ABC"]
            data.append(
                [m, p, *map(fmt, times), *[f"{times[0]/v:.2f}×" for v in times[1:]]]
            )
    parts.append(table(["Workload", "Cores", "A", "B", "C", "A/B", "A/C"], data))
    parts.append("## Socket comparison at 12 cores")
    data = []
    for m in ["mapq", "junctions", "hp1"]:
        for k in "ABC":
            times = [
                select("socket", m, 12, k, layout)
                for layout in ["prefix", "socket1", "split"]
            ]
            data.append(
                [m, k, *map(fmt, times), f"{(times[2]/median(times[:2])-1)*100:+.1f}%"]
            )
    parts.append(
        table(
            [
                "Workload",
                "Path",
                "Socket 0",
                "Socket 1",
                "Split",
                "Split vs compact mean",
            ],
            data,
        )
    )
    Path(__file__).with_name("tables.md").write_text("\n\n".join(parts) + "\n")


def placement_chart():
    import sys

    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from figures import chart
    from sweep import CASES, RECORDS

    data = [
        dict(
            workflow=r["workflow"],
            cores=r["cores"],
            reader=r["path"],
            records_s=RECORDS[CASES[r["workflow"]]] / float(r["seconds"]),
        )
        for r in read("medians.csv")
        if r["phase"] == "placement"
    ]
    svg = chart(
        "xeon",
        data,
        {"A": "A  Rolling views", "B": "B  BGZF producer", "C": "C  Ordered framer"},
    )
    Path(__file__).with_name("placement.svg").write_text(svg + "\n")


if __name__ == "__main__":
    results()
    placement_chart()
