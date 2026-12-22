"""Interleaved sequential scans, one process at a time."""

import csv
import hashlib
import os
import random
import subprocess
from pathlib import Path

n = Path(".pixi/workflows/recycling").resolve()
r = Path(".pixi/workflows/rolling").resolve()
files = {
    "flags": "atac",
    "fragments": "atac",
    "mapq": "rna",
    "junctions": "rna",
    "hp1": "ont",
    "yield": "ont",
}
records = {"atac": 30130250, "rna": 64428797, "ont": 678277}


def digest(rows):
    return hashlib.sha256(b"\n".join(sorted(rows.splitlines())) + b"\n").hexdigest()


refs = {
    m: digest((r / (("atac-flags" if m == "flags" else m) + ".ref")).read_bytes())
    for m in files
}
mask = [8, 6, 10, 12, 2, 4, 14, 0]
assert (
    len(
        {
            Path(
                f"/sys/devices/system/cpu/cpu{i}/topology/thread_siblings_list"
            ).read_text()
            for i in mask
        }
    )
    == 8
)
os.environ.pop("MODULAR_THREAD_BUSY_WAIT_US", None)


def commands(m, p):
    os.sched_setaffinity(0, mask[:p])
    assert os.sched_getaffinity(0) == set(mask[:p])
    os.environ["MODULAR_NUM_THREADS"] = str(p)
    common = [r / (files[m] + ".bam"), m]
    return {
        "previous": [n / "baseline", *common, str(p), "batch"],
        "batch": [n / "blaze", *common, str(p), "batch"],
        "views": [n / "blaze", *common, str(p), "scalar"],
        **{k: [r / k, *common, str(p)] for k in ["hts", "noodles"]},
    }


def run():
    rng = random.Random(631)
    with (n / "runs.csv").open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            "trial,workflow,cores,reader,seconds,cpu_seconds,peak_kib,records_s,sha256".split(
                ","
            )
        )
        for t in range(4):
            groups = (
                [(m, p) for p in (4, 8) for m in files]
                if t
                else [(m, 8) for m in ("junctions", "flags", "hp1")]
            )
            rng.shuffle(groups)
            for m, p in groups:
                options = list(commands(m, p).items())
                rng.shuffle(options)
                for k, cmd in options:
                    proc = subprocess.run(
                        [n / "measure", *cmd], capture_output=True, timeout=90
                    )
                    if proc.returncode:
                        raise RuntimeError(cmd, proc.stderr[:500])
                    out, stats = proc.stdout.rstrip(b"\n").rsplit(b"\n", 1)
                    assert digest(out) == refs[m], (k, m)
                    wall, cpu, rss = stats.decode().split()[:3]
                    writer.writerow(
                        [
                            t,
                            m,
                            p,
                            k,
                            wall,
                            cpu,
                            rss,
                            round(records[files[m]] / float(wall)),
                            refs[m],
                        ]
                    )
                    stream.flush()
                    print(t, m, p, k, wall, flush=True)


def extra():
    with (n / "alloc.csv").open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["workflow", "reader", "requests", "bytes"])
        for m in ["flags", "mapq", "hp1"]:
            for key, cmd in commands(m, 8).items():
                if key not in ("previous", "batch"):
                    continue
                q = subprocess.run(
                    cmd,
                    capture_output=True,
                    env=dict(os.environ, LD_PRELOAD=str(n / "kgen.so")),
                    timeout=60,
                    check=True,
                )
                assert digest(q.stdout) == refs[m]
                writer.writerow(
                    [m, key, *q.stderr.decode().split("alloc ")[1].split()[:2]]
                )
            vals = (
                subprocess.check_output(
                    [n / "cap", r / (files[m] + ".bam")], timeout=45
                )
                .decode()
                .split()
            )
            assert int(vals[0]) == records[files[m]] and int(vals[2]) == 0
            print("capacity", m, *vals, flush=True)
    with (n / "retained.csv").open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            ["trial", "held", "reader", "seconds", "cpu_seconds", "peak_kib"]
        )
        rng = random.Random(920)
        for t in range(1, 4):
            cases = [(b, k) for k in ["previous", "batch"] for b in [8, 64]]
            rng.shuffle(cases)
            for b, k in cases:
                cmd = commands("mapq", 8)[k]
                cmd[0] = n / ("hold" if k == "batch" else "baseline_hold")
                cmd[-1] = str(b)
                q = subprocess.run(
                    [n / "measure", *cmd], capture_output=True, check=True, timeout=60
                )
                out, stats = q.stdout.rstrip(b"\n").rsplit(b"\n", 1)
                assert digest(out) == refs["mapq"]
                writer.writerow([t, b, k, *stats.decode().split()[:3]])
                stream.flush()


if __name__ == "__main__":
    run()
    extra()
