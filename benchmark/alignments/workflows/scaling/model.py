"""Capacity model. Fit only four-core baseline service observations here."""

import csv
from collections import defaultdict
from pathlib import Path
from statistics import median
import sys
from sweep import CASES

ROOT = Path(__file__).parent
POLICIES = ["scalar", "batch", "B", "C", "D"]


def read(name):
    with (ROOT / name).open() as f:
        return list(csv.DictReader(f))


def parameters():
    stages = defaultdict(dict)
    for row in read("stages.csv"):
        if row["cores"] == "4":
            stages[row["workflow"], row["reader"]][row["stage"]] = (
                int(row["value"]) / 1e9
            )
    caller = {
        (row["workflow"], row["reader"]): float(row["caller_s"])
        for row in read("residency.csv")
        if row["cores"] == "4"
    }
    times = {}
    for m in CASES:
        v = stages[m, "views"]
        b = stages[m, "batches"]
        inflate = (v["inflate_ns"] + b["inflate_ns"]) / 2
        E = (v["emit_ns"] + b["emit_ns"]) / 2
        V = caller[m, "views"] - E - v["assist_ns"]
        W = caller[m, "batches"] - E - b["assist_ns"]
        R = v["admit_ns"]
        S = b["consumer_ns"]
        assert V > R and W > S
        times[m] = (inflate, V, W, R, S, E)
    return times


def score(values, p):
    inflate, V, W, R, S, E = values
    return {
        "scalar": max(V, inflate / (p - 1)) + E,
        "batch": max(W, inflate / (p - 1)) + E,
        "B": max(R, V - R, inflate / (p - 2)) + E,
        "C": max(W - S, S, inflate / (p - 2)) + E,
        "D": max(W - S, S / 2, inflate / (p - 3)) + E,
    }


def predict():
    times = parameters()
    with (ROOT / "parameters.csv").open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            [
                "workflow",
                "inflation",
                "view_caller",
                "batch_caller",
                "admission",
                "batch_consumer",
                "emit",
            ]
        )
        for m, t in times.items():
            w.writerow([m, *t])
    return {(m, n): score(times[m], n) for m in CASES for n in (4, 6, 8)}


def validate():
    predictions = predict()
    observations = defaultdict(list)
    for row in read("variants.csv"):
        observations[row["workflow"], int(row["cores"]), row["reader"]].append(
            float(row["seconds"])
        )
    losses = defaultdict(list)
    with (ROOT / "model.csv").open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            [
                "workflow",
                "cores",
                "policy",
                "predicted",
                "observed",
                "speedup_over_view",
                "regret",
                "selected",
            ]
        )
        for (m, n), est in predictions.items():
            assert all(len(observations[m, n, k]) == 3 for k in POLICIES)
            actual = {k: median(observations[m, n, k]) for k in POLICIES}
            best = min(actual, key=actual.get)
            chosen = min(est, key=est.get)
            for k in POLICIES:
                w.writerow(
                    [
                        m,
                        n,
                        k,
                        round(est[k], 6),
                        actual[k],
                        round(actual["scalar"] / actual[k], 4),
                        round(actual[k] / actual[best] - 1, 4),
                        int(k == chosen),
                    ]
                )
            for policy in POLICIES + ["model"]:
                losses[policy].append(
                    actual[chosen if policy == "model" else policy] / actual[best] - 1
                )
            print(
                m,
                n,
                *["%.3f" % actual[k] for k in POLICIES],
                best,
                chosen,
                round(100 * losses["model"][-1], 1),
            )
    for k, v in losses.items():
        print(
            k,
            "median / worst / within 5%",
            round(100 * median(v), 2),
            round(100 * max(v), 2),
            sum(x <= 0.05 for x in v),
        )


if __name__ == "__main__":
    if "--calibration" in sys.argv:
        for key, d in predict().items():
            print(key, min(d, key=d.get))
    else:
        validate()
