"""Profile one-worker BGZF delivery, BAM framing and checked reads on Linux."""

import argparse
import os
from pathlib import Path
import random

from bench import measure, summarize
from common import BIN, READERS, command, digest, metadata, save

# Preflight the public readers before using private lower bounds.
CASES = [
    (reader, mode) for mode in ("scan", "full", "header", "bgzf") for reader in READERS
]
CASES += [("blaze", "inflate"), ("blaze", "frame"), ("blaze", "strict")]


def validate(rows):
    records = rows["htslib", "scan"]["records"]
    size = rows["htslib", "bgzf"]["total"]
    if not records or not size:
        raise ValueError("Expected a nonempty BAM")
    expected = {
        "idle": (0, 0),
        "header": (0, rows["htslib", "header"]["total"]),
        "inflate": (0, size),
        "bgzf": (0, size),
        "frame": (records, size),
        "scan": (records, 0),
        "strict": (records, 0),
        "full": (records, rows["htslib", "full"]["total"]),
    }
    for (reader, mode), row in rows.items():
        result = row["records"], row["total"]
        if result != expected[mode]:
            raise ValueError(f"{reader} {mode}: {result} differs from {expected[mode]}")
    return expected


def run(paths, trials, seed):
    rng = random.Random(seed)
    cases = [(p, r, m) for p in paths for r, m in CASES]
    # Idle never opens the file. Only one invocation per reader per round.
    cases.extend((paths[0], r, "idle") for r in READERS)
    results = []
    baseline = {}
    for trial in range(trials + 1):
        if trial:
            rng.shuffle(cases)
        checks = {p: {} for p in paths}
        for path, reader, mode in cases:
            row = measure(command(reader, path, mode))
            checks[path][reader, mode] = row
            if trial:
                size = 0 if mode in ("idle", "header") else path.stat().st_size
                results.append(
                    dict(
                        row,
                        trial=trial,
                        path=str(path),
                        reader=reader,
                        mode=mode,
                        workers=1,
                        input_mib_s=size / 2**20 / row["seconds"],
                    )
                )
        for path, rows in checks.items():
            totals = validate(rows)
            if baseline.setdefault(path, totals) != totals:
                raise ValueError(f"Different totals across rounds for {path}")
        print(f"Verified round {trial}/{trials} (0 is warm-up)", flush=True)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths", type=Path, nargs="+")
    parser.add_argument("--cpu", type=int, required=True)
    parser.add_argument("--trials", type=int, default=5)
    parser.add_argument("--seed", type=int, default=67)
    parser.add_argument("--out", type=Path, default=BIN / "scan-profile.json")
    args = parser.parse_args()
    if args.trials < 1 or any(p.suffix != ".bam" for p in args.paths):
        parser.error("Provide BAM files and a positive trial count")
    if len(set(args.paths)) != len(args.paths):
        parser.error("Duplicate BAM path")
    build = metadata()
    os.sched_setaffinity(0, {args.cpu})
    hashes = {str(p): digest(p) for p in args.paths}
    rows = run(args.paths, args.trials, args.seed)
    if metadata() != build:
        raise RuntimeError("Driver build changed during profiling")
    summary = summarize(rows)
    save(
        args.out,
        dict(
            build=build,
            cpu=args.cpu,
            hashes=hashes,
            seed=args.seed,
            trials=rows,
            summary=summary,
        ),
    )
    for row in summary:
        print(
            Path(row["path"]).name,
            row["reader"],
            row["mode"],
            f'{row["seconds"]:.4f} s  {row["rss_mib"]:.2f} MiB',
        )


if __name__ == "__main__":
    main()
