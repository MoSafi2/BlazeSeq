"""Checked instrumented passes. Keep probe timings separate from reference times."""

from pathlib import Path
import csv
import os
import subprocess
from sweep import CASES

s = Path(__file__).parent
x = Path(".pixi/workflows")
z = x / "scaling"
cpu = [8, 6, 10, 12, 2, 4, 14, 0]
with (s / "stages.csv").open("w") as stats, (s / "queues.csv").open("w") as queues:
    writer = csv.writer(stats, lineterminator="\n")
    depths = csv.writer(queues, lineterminator="\n")
    writer.writerow(
        "workflow,cores,reader,seconds,cpu_seconds,stage,value,calls".split(",")
    )
    depths.writerow("workflow,cores,reader,queued_at_retirement,count".split(","))
    for n in [4, 6, 8]:
        os.sched_setaffinity(0, cpu[:n])
        os.environ["MODULAR_NUM_THREADS"] = str(n)
        for mode, file in CASES.items():
            ref = "atac-flags" if mode == "flags" else mode
            check = sorted((x / (ref + ".ref")).read_bytes().splitlines())
            for reader in ("views", "batches"):
                result = subprocess.run(
                    [
                        x / "measure",
                        z / "instrumented",
                        x / (file + ".bam"),
                        mode,
                        str(n),
                        "scalar" if reader == "views" else "batch",
                    ],
                    capture_output=True,
                    timeout=180,
                )
                if result.returncode:
                    raise RuntimeError(result.stderr[:500])
                rows = result.stdout.splitlines()
                wall, cpu_s, _ = rows.pop().decode().split()
                assert sorted(rows) == check
                fields = {}
                for line in result.stderr.decode().splitlines():
                    key, v, c = line.split()
                    fields[key] = (int(v), int(c))
                    if key.startswith("queue_"):
                        depths.writerow([mode, n, reader, key[6:], v])
                    else:
                        writer.writerow([mode, n, reader, wall, cpu_s, key, v, c])
                assert (
                    fields["compressed_bytes"][0]
                    == (x / (file + ".bam")).stat().st_size
                ), fields
                assert fields["inflate_ns"][1] == fields["compressed_bytes"][1]
                print(mode, n, reader, wall, fields["inflate_ns"], flush=True)
                stats.flush()
                queues.flush()
