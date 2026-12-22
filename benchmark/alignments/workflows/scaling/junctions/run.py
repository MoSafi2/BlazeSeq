"""Interleaved full-file passes. Run from the feature checkout."""

import csv
import hashlib
import os
import random
import subprocess
import time
from pathlib import Path

d = Path(".pixi/workflows/scaling/junctions")
r = Path(".pixi/workflows/rolling")
assert (r / "rna.bam").stat().st_size == 2369004089
ref = sorted((r / "junctions.ref").read_bytes().splitlines())
expected = [
    31958718,
    500605088,
    1929802758862452,
    50348598,
    1929823740822182,
    5900220,
    56349864,
    430501505828564,
    430519285294034,
]
assert len(ref) == 184374
totals = [0] * 4
for line in ref:
    tid, p, q, n = map(int, line.split())
    for i, v in enumerate([1, tid, p, q]):
        totals[i] += v * n
assert totals == expected[5:]
rng = random.Random(631)
mask = [8, 6, 10, 12, 2, 4, 14, 0]
os.environ.pop("MODULAR_THREAD_BUSY_WAIT_US", None)
with (d / "runs.csv").open("w") as stream:
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(
        "cores,trial,tool,stage,scan_wall,caller_cpu,process_cpu,emit_wall,emit_cpu,total_wall,check,sha256".split(
            ","
        )
    )
    for p, reps in [(8, 5), (4, 3)]:
        os.sched_setaffinity(0, mask[:p])
        assert os.sched_getaffinity(0) == set(mask[:p])
        os.environ["MODULAR_NUM_THREADS"] = str(p)
        for t in range(reps + 1):
            order = [
                (k, i)
                for k in ["blaze", "hts", "noodles"]
                for i in (range(6) if t else [4])
            ]
            rng.shuffle(order)
            for k, i in order:
                with (d / "output").open("wb") as out:
                    start = time.monotonic_ns()
                    proc = subprocess.run(
                        [d / k, r / "rna.bam", str(i), str(p)],
                        stdout=out,
                        stderr=subprocess.PIPE,
                        timeout=60,
                    )
                    total = time.monotonic_ns() - start
                assert proc.returncode == 0, proc.stderr
                a, b, c = [
                    list(map(int, line.split()[1:]))
                    for line in proc.stderr.splitlines()
                    if line.startswith(b"stamp ")
                ]
                data = (d / "output").read_bytes().splitlines()
                summary = data[0]
                n = [1, 3, 5, 9, 9, 0][i]
                assert list(map(int, summary.split())) == expected[:n] + [0] * (
                    9 - n
                ), (k, i, summary)
                result = sorted(data[1:])
                assert result == (ref if i >= 4 else []), (k, i)
                metrics = [
                    round(v / 1e9, 8)
                    for v in [
                        *(y - x for x, y in zip(a, b)),
                        c[0] - b[0],
                        c[1] - b[1],
                        total,
                    ]
                ]
                print(p, t, k, i, *metrics, flush=True)
                if t:
                    writer.writerow(
                        [
                            p,
                            t,
                            k,
                            i,
                            *metrics,
                            summary.decode(),
                            hashlib.sha256(b"\n".join(result)).hexdigest(),
                        ]
                    )
                    stream.flush()
