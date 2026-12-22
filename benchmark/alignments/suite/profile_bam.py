"""Measure checked BAM stages on one CPU, with BGZF removed outside timing."""

import argparse
import gzip
import os
from pathlib import Path
import random
import shutil
import statistics
import subprocess
import tempfile

from bench import measure
from common import BIN, ROOT, command, digest, metadata, save

STAGES = (
    "checked",
    "frame",
    "scan",
    "encoded",
    "bases",
    "scores",
    "cigar",
    "walk",
    "tags",
    "full",
)


def validate(rows, aggregate):
    if any(row["records"] != aggregate["records"] for row in rows.values()):
        raise ValueError("Record counts differ")
    totals = {key: row["total"] for key, row in rows.items()}
    if totals["scan"] != 0:
        raise ValueError("A view scan only counts records")
    for a, b in (("frame", "checked"), ("encoded", "bases"), ("walk", "tags")):
        if totals[a] != totals[b]:
            raise ValueError(f"{a} and {b} disagree")
    if (
        sum(totals[k] for k in ("bases", "scores", "cigar", "tags")) != totals["full"]
        or totals["full"] != aggregate["total"]
    ):
        raise ValueError("Decoded field counts disagree with HTSlib")


def run(path, raw, trials, seed):
    # Preflight the compressed file with HTSlib and the checked reader before
    # timing framing or any partial traversal. Read the exact same bytes each time.
    oracle = measure(command("htslib", path, "full"))
    if not oracle["records"]:
        raise ValueError("Expected a nonempty BAM")
    with gzip.open(path, "rb") as src, raw.open("wb") as dst:
        shutil.copyfileobj(src, dst, length=1024**2)
    result = dict(
        sha256=digest(path),
        decoded_sha256=digest(raw),
        decoded_bytes=raw.stat().st_size,
        records=oracle["records"],
        seed=seed,
        trials=[],
    )
    rng = random.Random(seed)
    for trial in range(-1, trials):
        order = list(STAGES)
        if trial >= 0:
            rng.shuffle(order)
        rows = {}
        for stage in order:
            rows[stage] = measure([BIN / "stages", raw, stage])
        validate(rows, oracle)
        if trial >= 0:
            result["trials"].append(rows)
    summary = {}
    for stage in STAGES:
        times = [r[stage]["seconds"] for r in result["trials"]]
        med = statistics.median(times)
        summary[stage] = dict(
            seconds=med,
            mad_seconds=statistics.median(abs(t - med) for t in times),
            ns_record=med * 1e9 / oracle["records"],
            total=rows[stage]["total"],
        )
        print(f"{stage:8} {med:.4f} s  {summary[stage]['ns_record']:.2f} ns/record")
    result["summary"] = summary
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bam", type=Path)
    parser.add_argument("--cpu", type=int, required=True)
    parser.add_argument("--trials", type=int, default=5)
    parser.add_argument("--seed", type=int, default=67)
    parser.add_argument("--out", type=Path, default=BIN / "profile.json")
    args = parser.parse_args()
    if args.trials < 1 or args.bam.suffix != ".bam":
        parser.error("Provide a .bam and a positive trial count")
    build = metadata()
    src = ROOT / "stages.mojo"
    compile_cmd = [
        "pixi",
        "run",
        "mojo",
        "build",
        "--Werror",
        "-O3",
        "-g1",
        "-I",
        ".",
        src,
        "-o",
        BIN / "stages",
    ]
    subprocess.run(compile_cmd, check=True)
    if metadata() != build:
        raise RuntimeError("Rebuild before profiling")
    os.sched_setaffinity(0, {args.cpu})
    with tempfile.TemporaryDirectory(dir=BIN) as tmp:
        result = run(args.bam, Path(tmp) / "inflated", args.trials, args.seed)
    save(
        args.out,
        dict(
            result,
            build=build,
            cpu=args.cpu,
            source=digest(src),
            executable=digest(BIN / "stages"),
            compile_command=compile_cmd,
        ),
    )


if __name__ == "__main__":
    main()
