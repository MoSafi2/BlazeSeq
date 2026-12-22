"""Summarize paired sparse samples. The frequency proxy is descriptive only."""

from analyze import read, med, root
from collections import defaultdict, Counter
import csv
from itertools import product

rows = read("frequency.csv")
detail = read("cores.csv")


def key(r):
    return r["workflow"], int(r["cores"]), r["driver"], int(r["trial"])


expected = list(product(["mapq", "hp1"], [8, 12, 28], ["blaze", "sparse"], range(1, 4)))
assert Counter(map(key, rows)) == Counter(expected)
bycpu = defaultdict(list)
for r in detail:
    bycpu[key(r)].append(r)
assert set(bycpu) == set(expected)
for r in rows:
    m, n, k, t = key(r)
    samples = bycpu[m, n, k, t]
    assert sorted(int(c["cpu"]) for c in samples) == list(range(n))
    if k == "sparse":
        assert sum(int(c["jobs"]) for c in samples) == {"mapq": 253095, "hp1": 65333}[m]
        assert int(r["samples"]) > 0
with (root / "frequency.medians.csv").open("w") as f:
    w = csv.writer(f, lineterminator="\n")
    fields = [
        "mean_mhz",
        "background_cpu_s",
        "job_us",
        "waits",
        "empty",
        "job_weighted_mhz",
        "cycle_proxy",
    ]
    w.writerow(
        [
            "workflow",
            "cores",
            "base_s",
            "sparse_s",
            "base_cpu_s",
            "sparse_cpu_s",
            "base_mhz",
            *fields,
            "empty_fraction",
            "job_cpu_estimate_s",
        ]
    )
    for m, n in product(["mapq", "hp1"], [8, 12, 28]):
        base, probe = (
            [r for r in rows if key(r)[:3] == (m, n, k)] for k in ("blaze", "sparse")
        )
        for r in probe:
            r["empty_fraction"] = int(r["empty"]) / int(r["waits"])
            r["job_cpu_estimate_s"] = float(r["job_us"]) * int(r["jobs"]) / 1e6
        vals = [
            med(group, field)
            for field in ("seconds", "cpu_seconds")
            for group in (base, probe)
        ]
        vals.append(med(base, "mean_mhz"))
        vals.extend(
            med(probe, field)
            for field in fields + ["empty_fraction", "job_cpu_estimate_s"]
        )
        w.writerow([m, n, *[round(x, 5) for x in vals]])
