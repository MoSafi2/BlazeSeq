"""Checked placement experiments, Linux dual Broadwell, under Slurm."""

import csv
import os
from pathlib import Path
import random
import resource
import subprocess
from sweep import CASES
from sample import observe

d = Path.cwd()
rng = random.Random(67)


def mask(layout, p):
    if layout == "split":
        return [*range(p // 2), *range(14, 14 + p // 2)]
    if layout == "socket1":
        return list(range(14, 14 + p))
    return list(range(p))


for cpu in range(28):
    assert (
        int(
            Path(
                f"/sys/devices/system/cpu/cpu{cpu}/topology/physical_package_id"
            ).read_text()
        )
        == cpu // 14
    )
refs = {
    m: sorted(
        (d / (("atac-flags" if m == "flags" else m) + ".ref")).read_bytes().splitlines()
    )
    for m in CASES
}
os.environ.pop("MODULAR_THREAD_BUSY_WAIT_US", None)


def run(phase, t, m, p, n, layout, kind):
    cpus = mask(layout, p)
    os.sched_setaffinity(0, cpus)
    assert os.sched_getaffinity(0) == set(cpus)
    os.environ["MODULAR_NUM_THREADS"] = str(p)
    exe = {"probe": "traced", "A": "blaze", "B": "variants", "C": "variants"}[kind]
    mode = "scalar" if kind in ("A", "probe") else kind
    cmd = [d / "measure", d / exe, d / (CASES[m] + ".bam"), m, str(n), mode]
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    result = subprocess.run(cmd, capture_output=True, timeout=100)
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    if result.returncode:
        raise RuntimeError((cmd, result.stderr[:500]))
    rows = result.stdout.splitlines()
    wall, cpu, rss = rows.pop().decode().split()
    assert sorted(rows) == refs[m], cmd
    meta = [phase, t, m, p, n, layout, kind]
    print(*meta, wall, cpu, flush=True)
    if kind == "probe":
        participants = []
        for line in result.stderr.decode().splitlines():
            if line.startswith("pool "):
                values = list(map(int, line.split()[1:]))
                participants.append(values)
                threads.writerow([m, p, n, *values])
        assert len(participants) == n and sum(row[0] for row in participants) == 1
        assert (
            sum(row[2] for row in participants)
            == {"rna": 253095, "ont": 65333}[CASES[m]]
        )
        counters.flush()
    if t:
        writer.writerow(
            [
                *meta,
                wall,
                cpu,
                rss,
                round(after.ru_utime - before.ru_utime, 6),
                round(after.ru_stime - before.ru_stime, 6),
                after.ru_nvcsw - before.ru_nvcsw,
                after.ru_nivcsw - before.ru_nivcsw,
                after.ru_inblock - before.ru_inblock,
            ]
        )
        out.flush()


with open("timings.csv", "w") as out, open("threads.csv", "w") as counters:
    writer = csv.writer(out, lineterminator="\n")
    threads = csv.writer(counters, lineterminator="\n")
    writer.writerow(
        "phase,trial,workflow,cores,workers,layout,path,seconds,cpu_seconds,peak_kib,user_s,system_s,voluntary,involuntary,block_in".split(
            ","
        )
    )
    threads.writerow(
        "workflow,cores,workers,caller,cpu_ns,jobs,job_ns,waits,wait_cpu_ns,empty_returns,locks,lock_cpu_ns,signals,signal_cpu_ns".split(
            ","
        )
    )
    for m in CASES:
        run("warm", 0, m, 8, 8, "prefix", "A")
    observe()
    for m in ("mapq", "hp1"):
        for p, n in [(4, 4), (8, 8), (12, 12), (28, 28), (28, 8)]:
            run("cpu", 1, m, p, n, "prefix", "probe")
    for t in (1, 2, 3):
        for m in ("mapq", "hp1"):
            for n in rng.sample([8, 12, 28], 3):
                run("pool", t, m, 28, n, "prefix", "A")
    for kind in ["B", "C"]:
        run("warm", 0, "mapq", 8, 8, "prefix", kind)
    groups = [(m, p) for m in CASES for p in (8, 12, 28)]
    for t in (1, 2, 3):
        rng.shuffle(groups)
        for m, p in groups:
            for kind in rng.sample(["A", "B", "C"], 3):
                run("placement", t, m, p, p, "prefix", kind)
    groups = [(m, k) for m in ("mapq", "junctions", "hp1") for k in ("A", "B", "C")]
    for t in (1, 2, 3):
        rng.shuffle(groups)
        for m, kind in groups:
            for layout in rng.sample(["prefix", "socket1", "split"], 3):
                run("socket", t, m, 12, 12, layout, kind)
