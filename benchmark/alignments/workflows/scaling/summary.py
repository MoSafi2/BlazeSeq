"""Reduce each complete trial matrix without pooling machines."""

from collections import defaultdict
import csv
from pathlib import Path
from statistics import median
import sys
from sweep import CASES, RECORDS


def load(path):
    groups = defaultdict(list)
    bymode = {}
    with open(path) as src:
        for row in csv.DictReader(src):
            m = row["workflow"]
            assert bymode.setdefault(m, row["sha256"]) == row["sha256"]
            groups[m, int(row["cores"]), row["reader"]].append(row)
    result = {}
    for key, rows in groups.items():
        assert sorted(int(row["trial"]) for row in rows) == [1, 2, 3], key

        def mid(k):
            return median(float(r[k]) for r in rows) if rows[0][k] else None

        values = {
            k: mid(k)
            for k in (
                "seconds",
                "cpu_seconds",
                "peak_kib",
                "records_s",
                "cycles",
                "instructions",
                "cache_refs",
                "cache_misses",
            )
        }
        values["ipc"] = (
            median(int(r["instructions"]) / int(r["cycles"]) for r in rows)
            if values["instructions"]
            else None
        )
        values["busy"] = median(
            float(r["cpu_seconds"]) / float(r["seconds"]) for r in rows
        )
        values["ins_record"] = (
            values["instructions"] / RECORDS[CASES[key[0]]]
            if values["instructions"]
            else None
        )
        values["spread"] = (
            max(float(r["seconds"]) for r in rows)
            / min(float(r["seconds"]) for r in rows)
            - 1
        )
        result[key] = values
    return result


if __name__ == "__main__":
    for arg in sys.argv[1:]:
        data = load(arg)
        with Path(arg).with_suffix(".medians.csv").open("w") as out:
            w = csv.writer(out, lineterminator="\n")
            w.writerow(
                ["workflow", "cores", "reader", *next(iter(data.values())), "speedup_4"]
            )
            for m in CASES:
                for n in sorted({i for _, i, _ in data}):
                    times = []
                    for reader in ["views", "batches", "hts", "noodles"]:
                        vals = data[m, n, reader]
                        speed = data[m, 4, reader]["seconds"] / vals["seconds"]
                        w.writerow(
                            [
                                m,
                                n,
                                reader,
                                *[
                                    round(x, 5) if x is not None else ""
                                    for x in vals.values()
                                ],
                                round(speed, 4),
                            ]
                        )
                        times.append("%.3f" % vals["seconds"])
                    print(m, n, *times)
