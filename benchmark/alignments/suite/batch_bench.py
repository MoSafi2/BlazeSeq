"""Warm, randomized BAM comparisons on physical cores with checked aggregates."""

import argparse
import csv
import os
import random
import time
from pathlib import Path

from bench import measure

SUITE = Path(__file__).parent
FILES = ("chr11", "hifi", "rna", "ontmod")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("corpus", type=Path)
    parser.add_argument("raw", type=Path)
    parser.add_argument("hts", type=Path)
    parser.add_argument("noodles", type=Path)
    parser.add_argument("--blaze", type=Path, default=Path(".pixi/phase3/blaze"))
    parser.add_argument(
        "--cpus", required=True, help="One logical CPU per physical core"
    )
    parser.add_argument("--workers", nargs="+", type=int, default=[1, 4, 8])
    parser.add_argument("--trials", type=int, default=3)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    cpus = list(map(int, args.cpus.split(",")))
    if len(set(cpus)) != len(cpus) or max(args.workers) > len(cpus):
        parser.error("Provide distinct CPUs for the largest worker count")
    with (SUITE / "compact-layout.csv").open() as baseline:
        expected = {
            (r["file"], r["mode"]): (int(r["records"]), int(r["total"]))
            for r in csv.DictReader(baseline)
            if r["phase"] == "whole" and r["reader"] == "new"
        }
    rng = random.Random(67)
    groups = [
        (f, phase, mode, n)
        for f in FILES
        for phase in ("raw", "whole")
        for mode in ("scan", "full")
        for n in args.workers
    ]
    fields = "trial,phase,file,mode,workers,reader,records,total,seconds,cpu_seconds,rss_mib,records_s"
    with args.out.open("w") as out:
        writer = csv.DictWriter(out, fieldnames=fields.split(","), lineterminator="\n")
        writer.writeheader()
        for trial in range(args.trials + 1):
            order = groups.copy()
            rng.shuffle(order)
            begin = time.monotonic()
            for f, phase, mode, n in order:
                path = (
                    args.corpus / (f + ".bam")
                    if phase == "whole"
                    else args.raw / (f + ".raw")
                )
                os.sched_setaffinity(0, cpus[:n])
                os.environ["MODULAR_NUM_THREADS"] = str(n)
                # The raw peers and scalar path have no parallel field decoder.
                jobs = []
                if phase == "whole" or n == 1:
                    jobs.extend(
                        [
                            (
                                "htslib",
                                [
                                    args.hts,
                                    path,
                                    str(n),
                                    "decode" if mode == "full" else mode,
                                ],
                            ),
                            ("noodles", [args.noodles, path, mode, str(n)]),
                            ("scalar", [args.blaze, path, mode, str(n), "scalar"]),
                        ]
                    )
                if phase == "whole" or mode == "full" or n == 1:
                    jobs.append(("batch", [args.blaze, path, mode, str(n), "batch"]))
                rng.shuffle(jobs)
                for name, cmd in jobs:
                    row = measure(cmd)
                    if (row["records"], row["total"]) != expected[f, mode]:
                        raise ValueError((cmd, row, expected[f, mode]))
                    if trial:
                        writer.writerow(
                            dict(
                                trial=trial,
                                phase=phase,
                                file=f,
                                mode=mode,
                                workers=n,
                                reader=name,
                                **row,
                            )
                        )
                        out.flush()
            print("round", trial, round(time.monotonic() - begin, 2), flush=True)


if __name__ == "__main__":
    main()
