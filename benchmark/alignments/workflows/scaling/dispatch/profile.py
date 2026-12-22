"""One separate frequency, scheduler and decoder CPU pass per selected configuration."""

import csv
import os
from pathlib import Path
import random
from statistics import mean
import subprocess
import sys
import time
from run import plans, digest, CASES

host = sys.argv[1]
assert host in ("xeon", "i7")
d = Path.cwd()
cores = list(range(28)) if host == "xeon" else [8, 6, 10, 12, 2, 4, 14, 0]
groups = [
    (m, p, k)
    for m in ["mapq", "hp1"]
    for p in ([8, 12, 28] if host == "xeon" else [8])
    for k in ["B1", "B4", "W1", "W2", "W4", "W8", "P1", "P4", "P128L", "hts", "noodles"]
]
random.Random(67).shuffle(groups)
os.environ.pop("MODULAR_THREAD_BUSY_WAIT_US", None)
with open(host + ".profile.csv", "w") as stream:
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(
        "workflow,cores,plan,seconds,cpu,mean_mhz,caller_s,other_s,worker_s,sampled,job_us,estimated_job_s,waits,empty,head_waits,sha256".split(
            ","
        )
    )
    for m, p, k in groups:
        exe, arg, path, width, cap = plans(m, p)[k]
        os.environ["MODULAR_NUM_THREADS"] = str(p)
        mask = cores[:p]
        os.sched_setaffinity(0, mask)
        assert os.sched_getaffinity(0) == set(mask)
        cmd = [
            d / ("sampled" if path else exe.replace("_time", "")),
            d / (CASES[m] + ".bam"),
            m,
            str(arg),
        ]
        if path:
            cmd += [path, str(width), str(cap)]
        freq = []
        tasks = {}
        start = time.monotonic()
        with open("profile.out", "wb") as out, open("profile.err", "wb") as err:
            proc = subprocess.Popen(cmd, stdout=out, stderr=err)
            root = Path(f"/proc/{proc.pid}/task")
            try:
                while proc.poll() is None:
                    if time.monotonic() - start > 120:
                        raise TimeoutError(cmd)
                    if time.monotonic() - start >= (len(freq) // p + 1) * 0.095:
                        freq.extend(
                            int(
                                Path(
                                    f"/sys/devices/system/cpu/cpu{i}/cpufreq/scaling_cur_freq"
                                ).read_text()
                            )
                            / 1000
                            for i in mask
                        )
                    for thread in root.glob("[0-9]*"):
                        try:
                            tasks[thread.name] = int(
                                (thread / "schedstat").read_text().split()[0]
                            )
                        except (FileNotFoundError, ProcessLookupError):
                            pass
                    time.sleep(0.01)
            finally:
                if proc.poll() is None:
                    proc.kill()
                    proc.wait()
        elapsed = time.monotonic() - start
        assert proc.returncode == 0
        hashed = digest(Path("profile.out").read_bytes().splitlines())
        assert hashed == digest((d / (m + ".ref")).read_bytes().splitlines())
        caller = tasks.pop(str(proc.pid)) / 1e9
        other = sum(tasks.values()) / 1e9
        fields = [""] * 7
        if path:
            lines = Path("profile.err").read_text().splitlines()
            bg = [
                list(map(int, line.split()[2:]))
                for line in lines
                if line.startswith("sparse 0 ")
            ]
            assert len(bg) == p - 2
            service, jobs, sampled, ns, *_ = map(sum, zip(*bg))
            (q,) = [line.split()[1:] for line in lines if line.startswith("queue ")]
            assert jobs == int(q[0]) == {"mapq": 253095, "hp1": 65333}[m]
            fields = [
                service / 1e9,
                sampled,
                ns / sampled / 1e3,
                ns / sampled * jobs / 1e9,
                *q[2:],
            ]
        writer.writerow(
            [
                m,
                p,
                k,
                elapsed,
                caller + other,
                mean(freq),
                caller,
                other,
                *fields,
                hashed,
            ]
        )
        stream.flush()
        print(m, p, k, round(elapsed, 3), round(mean(freq)), fields[:3], flush=True)
