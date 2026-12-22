"""Estimate the saturation point from a four-core caller/worker sample per host."""

from collections import defaultdict
import csv
from pathlib import Path
from statistics import median
from summary import load
from sweep import CASES

ROOT = Path(__file__).parent


def assess(host, writer):
    observed = load(ROOT / f"{host}.csv")
    budgets = sorted({n for m, n, k in observed})
    with (
        ROOT / ("residency.csv" if host == "local" else "xeon.residency.csv")
    ).open() as f:
        samples = {
            (r["workflow"], r["reader"]): r
            for r in csv.DictReader(f)
            if r["cores"] == "4"
        }
    stats = defaultdict(list)
    for m in CASES:
        for reader in ["views", "batches"]:
            row = samples[m, reader]
            caller = float(row["caller_s"])
            workers = float(row["worker_s"])
            knee = 1 + workers / caller
            chosen = next((n for n in budgets if n >= knee), budgets[-1])
            actual = {n: observed[m, n, reader]["seconds"] for n in budgets}
            best = min(actual, key=actual.get)
            for n in budgets:
                ideal = max(caller, workers / (n - 1))
                regret = actual[n] / actual[best] - 1
                writer.writerow(
                    [
                        host,
                        m,
                        reader,
                        round(knee, 3),
                        chosen,
                        best,
                        n,
                        round(ideal, 6),
                        actual[n],
                        round(regret, 5),
                    ]
                )
                if n == chosen:
                    stats["estimated"].append(regret)
                stats[n].append(regret)
            print(
                host,
                m,
                reader,
                round(knee, 2),
                chosen,
                best,
                round(100 * stats["estimated"][-1], 1),
            )
    for k, v in stats.items():
        print(
            host,
            k,
            "median / worst / within 5%",
            round(median(v) * 100, 1),
            round(max(v) * 100, 1),
            sum(x <= 0.05 for x in v),
        )


if __name__ == "__main__":
    with (ROOT / "budget.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            "host,workflow,reader,knee,chosen,best,cores,ideal,observed,regret".split(
                ","
            )
        )
        for machine in ["local", "xeon"]:
            assess(machine, writer)
