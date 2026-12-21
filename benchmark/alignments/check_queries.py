"""Compare BAI and CSI results with samtools on the two benchmark BAMs."""

import argparse
from pathlib import Path
import random
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("--samtools", default="samtools")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    for chrom, length in [("11", 135006516), ("20", 63025520)]:
        path = args.inputs / f"chr{chrom}.bam"
        rng = random.Random(67)
        spans = [(0, 1), (16383, 2), (100000, 500), (10000, 500000), (length - 1, 1)]
        for _ in range(35):
            spans.append((rng.randrange(length // 1000000 * 1000000), rng.randrange(1, 30000)))
        coords = []
        expected = []
        for start, size in spans:
            end = start + size
            coords.extend([str(start), str(end)])
            cmd = [args.samtools, "view", path, f"{chrom}:{start + 1}-{end}"]
            for line in subprocess.check_output(cmd).splitlines():
                name, flag, _, pos, _ = line.split(b"\t", 4)
                expected.append(b" ".join((name, flag, pos)))
            expected.append(b"#")
        for suffix in [".bai", ".csi"]:
            cmd = [
                "pixi", "run", "mojo", "run", "--Werror", "-I", ".",
                "benchmark/alignments/query.mojo", path, suffix, chrom, str(args.workers), *coords,
            ]
            actual = subprocess.check_output(cmd).splitlines()
            if actual != expected:
                raise RuntimeError(f"Region mismatch for {path}{suffix}")
            print(path, suffix, len(spans), "regions,", len(actual) - len(spans), "hits")


if __name__ == "__main__":
    main()
