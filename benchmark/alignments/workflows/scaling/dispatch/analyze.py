"""Validate trial coverage and reduce without mixing machines or timing paths."""

import csv
from collections import defaultdict, Counter
from pathlib import Path
from statistics import median
import sys

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root.parent))
from run import plans, CASES  # noqa: E402
from sweep import RECORDS  # noqa: E402


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def key(r):
    return r["workflow"], int(r["cores"]), r["plan"]


def groups(path, keys, trials):
    data = defaultdict(list)
    for r in rows(path):
        data[key(r)].append(r)
    assert set(data) == keys, path
    assert all(
        sorted(int(r["trial"]) for r in group) == list(range(1, trials + 1))
        for group in data.values()
    ), path
    return data


def mid(group, k):
    return median(float(r[k]) for r in group)


def analyze(host):
    cores = [8] if host == "i7" else [8, 12, 28]
    configs = [(m, p, k) for m in CASES for p in cores for k in plans(m, p)]
    times = groups(root / (host + ".csv"), set(configs), 3)
    lat = groups(
        root / (host + ".latency.csv"),
        {k for k in configs if k[0] in ("flags", "mapq", "hp1")},
        5,
    )
    prof = rows(root / (host + ".profile.csv"))
    assert Counter(map(key, prof)) == Counter(
        (m, n, k)
        for m in ["mapq", "hp1"]
        for n in cores
        for k in [
            "B1",
            "B4",
            "W1",
            "W2",
            "W4",
            "W8",
            "P1",
            "P4",
            "P128L",
            "hts",
            "noodles",
        ]
    )
    hashes = {r["workflow"]: r["sha256"] for r in rows(root.parent / "local.csv")}
    for r in prof:
        assert r["sha256"] == hashes[r["workflow"]]
        if r["sampled"]:
            assert int(r["sampled"]) > 0
    with (root / (host + ".medians.csv")).open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        metrics = "wall cpu peak_kib voluntary involuntary block_in members groups waits empty head_waits".split()
        writer.writerow(
            [
                "workflow",
                "cores",
                "plan",
                *metrics,
                "spread",
                "M_records_s",
                "busy",
                "first_ms",
                "first_min_ms",
                "first_max_ms",
                "speedup_previous",
            ]
        )
        for config in configs:
            m, p, name = config
            values = times[config]
            exe, arg, path, k, cap = plans(m, p)[name]
            for r in values:
                assert r["sha256"] == hashes[m] and not r["first_ns"]
                assert (arg, k, cap) == tuple(
                    int(r[c]) for c in ("argument", "group", "slots")
                )
                if exe == "driver":
                    assert (
                        int(r["members"])
                        == dict(atac=93328, ont=65333, rna=253095)[CASES[m]]
                    )
                    if k:
                        assert int(r["groups"]) == (int(r["members"]) + k - 1) // k
            ts = [float(r["wall"]) for r in values]
            wall = median(ts)
            spread = max(ts) / min(ts) - 1
            cpu = median(float(r["cpu"]) / float(r["wall"]) for r in values)
            first = [int(r["first_ns"]) / 1e6 for r in lat.get(config, [])]
            latency = (
                [round(f(first), 4) for f in (median, min, max)] if first else [""] * 3
            )
            writer.writerow(
                [
                    m,
                    p,
                    name,
                    *[mid(values, k) if values[0][k] else "" for k in metrics],
                    round(spread, 4),
                    round(RECORDS[CASES[m]] / wall / 1e6, 5),
                    round(cpu, 4),
                    *latency,
                    round(mid(times[m, p, "previous"], "wall") / wall, 4),
                ]
            )
    print(
        host,
        len(times) * 3,
        "full passes,",
        len(lat) * 5,
        "first records,",
        len(prof),
        "diagnostic passes",
    )
    if host == "i7":
        pilot = groups(root / "i7.combined.csv", set(configs), 3)
        with (root / "observer.csv").open("w") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(["workflow", "plan", "combined_s", "clean_s", "ratio"])
            for config in configs:
                m, p, name = config
                assert all(r["sha256"] == hashes[m] for r in pilot[config])
                combo = mid(pilot[config], "wall")
                plain = mid(times[config], "wall")
                writer.writerow([m, name, combo, plain, round(combo / plain, 4)])


if __name__ == "__main__":
    for host in sys.argv[1:] or ["i7", "xeon"]:
        analyze(host)
