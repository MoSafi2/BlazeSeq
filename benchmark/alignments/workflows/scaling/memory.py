"""Count retired loads, stores, L3 load misses and allocator requests."""

from pathlib import Path
import csv
import subprocess
import os
from sweep import CASES

s = Path(__file__).parent
x = Path(".pixi/workflows")
z = x / "scaling"
r = x / "rolling"
subprocess.run(
    [
        "gcc",
        "-O3",
        "-Wall",
        "-Werror",
        "-fPIC",
        "-shared",
        s / "alloc.c",
        "-o",
        z / "alloc.so",
    ],
    check=True,
)
os.sched_setaffinity(0, [8, 6, 10, 12, 2, 4, 14, 0])
os.environ["MODULAR_NUM_THREADS"] = "8"
events = "cpu_core/mem_inst_retired.all_loads/u,cpu_core/mem_inst_retired.all_stores/u,cpu_core/mem_load_retired.l3_miss/u"
with (s / "memory.csv").open("w") as out:
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(
        "workflow,reader,loads,stores,l3_miss,requests,requested_bytes,block_requests,block_bytes".split(
            ","
        )
    )
    for mode, file in CASES.items():
        ref = "atac-flags" if mode == "flags" else mode
        for reader in ["views", "batches", "hts", "noodles"]:
            mojo = reader in ("views", "batches")
            cmd = [r / ("blaze" if mojo else reader), x / (file + ".bam"), mode, "8"]
            if mojo:
                cmd.append("batch" if reader == "batches" else "scalar")
            vals = [mode, reader]
            for action in (
                ["perf", "stat", "-x,", "-e", events, "--"],
                ["env", f"LD_PRELOAD={z.resolve()}/alloc.so"],
            ):
                result = subprocess.run(
                    [*action, *cmd], capture_output=True, timeout=120
                )
                assert result.returncode == 0, result.stderr[:500]
                assert sorted(result.stdout.splitlines()) == sorted(
                    (x / (ref + ".ref")).read_bytes().splitlines()
                )
                lines = result.stderr.decode().splitlines()
                if action[0] == "perf":
                    counters = [
                        line.split(",") for line in lines if line and line[0].isdigit()
                    ]
                    assert len(counters) == 3 and all(
                        float(v[4]) >= 99.9 for v in counters
                    ), lines
                    vals.extend(int(v[0]) for v in counters)
                else:
                    vals.extend(
                        next(
                            line for line in lines if line.startswith("alloc ")
                        ).split()[1:]
                    )
            writer.writerow(vals)
            out.flush()
