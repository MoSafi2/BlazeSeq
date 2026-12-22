"""Interleaved full-file dispatch comparison. Execute from the staging directory."""

import csv
import hashlib
import os
from pathlib import Path
import random
import resource
import subprocess
import sys
from sweep import CASES


def plans(m, p):
    narrow = 2 * (p - 1)
    wide = 8 * (p - 2)
    result = {"previous": ("original", p, "B", 0, narrow)}
    for k in (1, 2, 4, 8):
        result[f"B{k}"] = ("driver", p, "B", k, narrow)
        result[f"W{k}"] = ("driver", p, "B", k, wide)
    for k in (1, 4, 0):
        result[f"P{k}" if k else "P128"] = ("driver", p, "P", k, wide)
    result["P128L"] = ("driver", p, "P", 0, 32 * (p - 2))
    for k in ("hts", "noodles"):
        result[k] = (k + "_time", p, "", 0, 0)
        result[k + "-matched"] = (k + "_time", p - 2, "", 0, 0)
    if m in ("junctions", "fragments", "yield"):
        return {
            k: result[k]
            for k in ["previous", "B1", "W4", "P1", "P4", "P128L", "hts", "noodles"]
        }
    return result


def digest(rows):
    return hashlib.sha256(b"\n".join(sorted(rows)) + b"\n").hexdigest()


def main(host, combined=False):
    assert host in ["i7", "xeon"]
    budgets = [8] if host == "i7" else [8, 12, 28]
    mask = [8, 6, 10, 12, 2, 4, 14, 0] if host == "i7" else list(range(28))
    assert len(
        {
            Path(
                f"/sys/devices/system/cpu/cpu{i}/topology/thread_siblings_list"
            ).read_text()
            for i in mask
        }
    ) == len(mask)
    d = Path.cwd()
    refs = {
        m: digest(
            (d / (("atac-flags" if m == "flags" else m) + ".ref"))
            .read_bytes()
            .splitlines()
        )
        for m in CASES
    }
    os.environ.pop("MODULAR_THREAD_BUSY_WAIT_US", None)
    rng = random.Random(67)
    groups = [(m, p) for m in CASES for p in budgets]
    with open(host + (".combined" if combined else "") + ".csv", "w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            "trial,workflow,cores,plan,argument,group,slots,wall,cpu,peak_kib,first_ns,voluntary,involuntary,block_in,members,groups,waits,empty,head_waits,sha256".split(
                ","
            )
        )
        for trial in range(4):
            rng.shuffle(groups)
            for m, p in groups:
                if not trial and (p != 8 or m not in ("mapq", "hp1", "flags")):
                    continue
                os.sched_setaffinity(0, mask[:p])
                assert os.sched_getaffinity(0) == set(mask[:p])
                os.environ["MODULAR_NUM_THREADS"] = str(p)
                options = plans(m, p)
                names = (
                    list(options)
                    if trial
                    else ["hts", "noodles", "previous", "B1", "W4", "P128L"]
                )
                rng.shuffle(names)
                for name in names:
                    exe, arg, path, k, cap = options[name]
                    binary = (
                        exe
                        if combined
                        else {
                            "driver": "plain",
                            "original": "baseline",
                            "hts_time": "hts",
                            "noodles_time": "noodles",
                        }[exe]
                    )
                    cmd = [
                        d / "measure",
                        d / binary,
                        d / (CASES[m] + ".bam"),
                        m,
                        str(arg),
                    ]
                    if path:
                        cmd += [path, str(k), str(cap)]
                    before = resource.getrusage(resource.RUSAGE_CHILDREN)
                    res = subprocess.run(cmd, capture_output=True, timeout=120)
                    after = resource.getrusage(resource.RUSAGE_CHILDREN)
                    if res.returncode:
                        raise RuntimeError((cmd, res.stderr[:500]))
                    rows = res.stdout.splitlines()
                    wall, cpu, rss = rows.pop().decode().split()
                    assert digest(rows) == refs[m], cmd
                    counters = {
                        line.split()[0]: line.split()[1:]
                        for line in res.stderr.decode().splitlines()
                        if line
                    }
                    first = ""
                    if combined:
                        first = int(counters["first"][0])
                        assert 0 < first < float(wall) * 1e9
                    queue = counters.get("queue", [""] * 5)
                    if exe == "driver":
                        members = {"atac": 93328, "ont": 65333, "rna": 253095}[CASES[m]]
                        assert int(queue[0]) == members
                        if k:
                            assert int(queue[1]) == (members + k - 1) // k
                    if trial:
                        writer.writerow(
                            [
                                trial,
                                m,
                                p,
                                name,
                                arg,
                                k,
                                cap,
                                wall,
                                cpu,
                                rss,
                                first,
                                after.ru_nvcsw - before.ru_nvcsw,
                                after.ru_nivcsw - before.ru_nivcsw,
                                after.ru_inblock - before.ru_inblock,
                                *queue,
                                refs[m],
                            ]
                        )
                        stream.flush()
                    print(trial, m, p, name, wall, cpu, first, *queue, flush=True)


if __name__ == "__main__":
    main(sys.argv[1], "--combined" in sys.argv)
