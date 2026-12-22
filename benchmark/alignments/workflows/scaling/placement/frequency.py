"""Sparse job CPU samples plus read-only frequency observations under Slurm."""

import csv
from collections import Counter
import os
from pathlib import Path
import random
from statistics import mean
import subprocess
import time
from sweep import CASES

d = Path.cwd()
rng = random.Random(67)


def cpufreq(i):
    return Path(f"/sys/devices/system/cpu/cpu{i}/cpufreq")


def sample(m, n, k, t):
    os.environ["MODULAR_NUM_THREADS"] = str(n)
    cmd = [
        "taskset",
        "-c",
        f"0-{n-1}",
        d / "measure",
        d / k,
        d / (CASES[m] + ".bam"),
        m,
        str(n),
        "scalar",
    ]
    snapshots = []
    with open("freq.err", "wb") as err, open("freq.out", "wb") as out:
        proc = subprocess.Popen(cmd, stdout=out, stderr=err)
        while proc.poll() is None:
            time.sleep(0.095)
            if proc.poll() is None:
                snapshots.append(
                    [
                        int((cpufreq(i) / "scaling_cur_freq").read_text()) / 1000
                        for i in range(n)
                    ]
                )
    assert proc.returncode == 0
    rows = Path("freq.out").read_bytes().splitlines()
    seconds, cpu, _ = rows.pop().decode().split()
    assert sorted(rows) == sorted((d / (m + ".ref")).read_bytes().splitlines())
    mhz = list(map(mean, zip(*snapshots)))
    rates = Counter()
    threads = []
    for line in Path("freq.err").read_text().splitlines():
        if line.startswith("core "):
            _, idx, jobs = line.split()
            rates[int(idx)] += int(jobs)
        elif line.startswith("sparse "):
            threads.append(list(map(int, line.split()[1:])))
    values = [""] * 8
    if k == "sparse":
        assert (
            sum(r[0] == 0 for r in threads) == n - 1
            and sum(r[0] == 1 for r in threads) <= 1
            and sum(r[2] for r in threads) == sum(rates.values())
            and sum(rates.values()) == {"mapq": 253095, "hp1": 65333}[m]
        )
        bg = [r for r in threads if not r[0]]
        service, jobs, sampled, job_ns, waits, empty = map(
            sum, zip(*(r[1:] for r in bg))
        )
        job_us = job_ns / sampled / 1e3
        weighted = sum(mhz[i] * rates[i] for i in rates) / sum(rates.values())
        values = [
            service / 1e9,
            jobs,
            sampled,
            job_us,
            waits,
            empty,
            weighted,
            job_us * weighted,
        ]
    for i, freq in enumerate(mhz):
        cores.writerow(
            [t, m, n, k, i, len(snapshots), freq, rates[i] if k == "sparse" else ""]
        )
    totals.writerow([t, m, n, k, seconds, cpu, mean(mhz), *values])
    print(t, m, n, k, seconds, cpu, round(mean(mhz)), values[3], flush=True)


with open("frequency.csv", "w") as stream, open("cores.csv", "w") as detail:
    totals = csv.writer(stream, lineterminator="\n")
    cores = csv.writer(detail, lineterminator="\n")
    totals.writerow(
        "trial,workflow,cores,driver,seconds,cpu_seconds,mean_mhz,background_cpu_s,jobs,samples,job_us,waits,empty,job_weighted_mhz,cycle_proxy".split(
            ","
        )
    )
    cores.writerow("trial,workflow,cores,driver,cpu,readings,mean_mhz,jobs".split(","))
    print(
        (cpufreq(0) / "scaling_driver").read_text(),
        (cpufreq(0) / "scaling_governor").read_text(),
        flush=True,
    )
    groups = [(m, n) for m in ["mapq", "hp1"] for n in (8, 12, 28)]
    for t in (1, 2, 3):
        rng.shuffle(groups)
        for m, n in groups:
            for k in rng.sample(["blaze", "sparse"], 2):
                sample(m, n, k, t)
                stream.flush()
                detail.flush()
