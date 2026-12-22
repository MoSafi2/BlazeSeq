"""Cross-check raw experiment matrices, per-file byte counts and table digests."""

from collections import Counter
import itertools
from model import read, POLICIES
from sweep import CASES, RECORDS

readers = ["views", "batches", "hts", "noodles"]
digests = {}


def matrix(name, cols, *dims):
    rows = read(name + ".csv")
    keys = Counter(tuple(r[k] for k in cols.split()) for r in rows)
    assert keys == Counter(tuple(map(str, t)) for t in itertools.product(*dims)), name
    return rows


for machine, budgets in [("local", [4, 6, 8]), ("xeon", [4, 8, 12, 16, 24, 28])]:
    for row in matrix(
        machine, "workflow cores reader trial", CASES, budgets, readers, [1, 2, 3]
    ):
        m = row["workflow"]
        assert digests.setdefault(m, row["sha256"]) == row["sha256"]
        assert int(row["records_s"]) == round(RECORDS[CASES[m]] / float(row["seconds"]))
        assert float(row["cpu_seconds"]) > 0 and int(row["peak_kib"]) > 0
        if machine == "local":
            assert int(row["cycles"]) > 0 and int(row["instructions"]) > 0
assert len(set(digests.values())) == 6

matrix("variants", "workflow cores reader trial", CASES, [4, 6, 8], POLICIES, [1, 2, 3])
reserve = ["batch", "reserved_batch", "C", "reserved_C", "B"]
matrix("reserve", "workflow reader trial", CASES, reserve, [1, 2, 3])
matrix("reserve.alloc", "workflow reader", CASES, reserve)
matrix(
    "topology",
    "workflow placement trial",
    ["flags", "hp1"],
    ["socket0", "socket1", "split"],
    [1, 2, 3],
)
matrix("residency", "workflow cores reader", CASES, [4, 8], readers)
matrix("xeon.residency", "workflow cores reader", CASES, [4], readers[:2])
matrix("memory", "workflow reader", CASES, readers)
matrix("kgen", "workflow reader", CASES, readers[:2])
stages = read("stages.csv")
names = {r["stage"] for r in stages}
assert len(names) == 19
matrix("stages", "workflow cores reader stage", CASES, [4, 6, 8], readers[:2], names)


def key(r):
    return r["workflow"], r["cores"], r["reader"]


counts = Counter()
for r in read("queues.csv"):
    counts[key(r)] += int(r["count"])
sizes = {}
for r in stages:
    stage = r["stage"]
    file = CASES[r["workflow"]]
    if stage == "pending_head":
        assert counts[key(r)] == int(r["calls"])
    if stage in ("compressed_bytes", "inflated_bytes"):
        assert sizes.setdefault((file, stage), int(r["value"])) == int(r["value"])
    if stage == "batch_rows" and r["reader"] == "batches":
        assert int(r["value"]) == RECORDS[file]
for r in stages:
    if r["stage"] == "copy_bytes" and r["reader"] == "views":
        assert int(r["value"]) == sizes[CASES[r["workflow"]], "inflated_bytes"]
print(
    "Complete matrices, consistent outputs, byte totals, row counts and queue histograms."
)
