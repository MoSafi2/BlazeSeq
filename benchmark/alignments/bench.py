"""Run from the root after building the pinned alignment suite and drivers."""

import argparse
import csv
import hashlib
import itertools
from pathlib import Path
import random
import subprocess as sp
import tempfile

BIN = Path(".pixi/alignment-suite")
SAMTOOLS = BIN / "samtools-1.25/samtools"
DRIVERS = {
    "blaze": BIN / "write_blaze",
    "hts": BIN / "write_hts",
    "noodles": BIN / "rust/release/rewrite",
}


def digest(path):
    with sp.Popen([SAMTOOLS, "view", path], stdout=sp.PIPE) as proc:
        result = hashlib.file_digest(proc.stdout, "sha256").digest()
        if proc.wait():
            raise RuntimeError(f"Invalid alignment stream: {path}")
        return result


def cases(stem):
    for src, dst in itertools.product(("sam", "bam"), repeat=2):
        for label in DRIVERS:
            for mode in ("checked", "preload"):
                yield stem.with_suffix("." + src), dst, label, mode, 1
            if src == dst == "bam":
                yield stem.with_suffix(".bam"), dst, label, "checked", 4
        if src == dst:
            for mode in ("raw", "preload_raw"):
                yield stem.with_suffix("." + src), dst, "blaze", mode, 1
    for mode in ("index", "standalone"):
        yield stem.with_suffix(".bam"), "bam", "blaze", mode, 4


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stems", nargs="+", type=Path)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--results", type=Path, required=True)
    args = parser.parse_args()
    jobs = [job for stem in args.stems for job in cases(stem)]
    expected = {src: digest(src) for src in {job[0] for job in jobs}}
    with tempfile.TemporaryDirectory(dir=BIN) as temp, args.results.open("w") as log:
        output = csv.writer(log, lineterminator="\n")
        output.writerow(
            "dataset,input,output,driver,mode,workers,trial,records,ns,rss_kib,bytes".split(
                ","
            )
        )
        rng = random.Random(42)
        for trial in range(args.repeats):
            rng.shuffle(jobs)
            for src, ext, label, mode, workers in jobs:
                dst = Path(temp) / (src.stem + "-" + mode + "." + ext)
                rss = Path(temp) / "rss"
                cmd = [
                    "/usr/bin/time",
                    "-o",
                    rss,
                    "-f",
                    "%M",
                    DRIVERS[label],
                    src,
                    dst,
                    mode,
                    str(workers),
                ]
                count, ns = map(int, sp.check_output(cmd).split())
                if trial == 0:
                    if digest(dst) != expected[src]:
                        raise ValueError(f"record mismatch for {cmd}")
                    if label == "blaze":
                        n, _ = sp.check_output(
                            [BIN / "rust/release/suite", dst, "full", "1"]
                        ).split()
                        if int(n) != count:
                            raise ValueError("noodles count mismatch")
                    if mode in ("standalone", "index"):
                        if not any(
                            Path(str(dst) + ending).is_file()
                            for ending in (".bai", ".csi")
                        ):
                            raise ValueError("Missing index")
                        stats = sp.check_output(
                            [SAMTOOLS, "idxstats", dst]
                        ).splitlines()
                        if (
                            sum(sum(map(int, row.split()[2:])) for row in stats)
                            != count
                        ):
                            raise ValueError("index statistics mismatch")
                output.writerow(
                    [
                        src.stem,
                        src.suffix[1:],
                        ext,
                        label,
                        mode,
                        workers,
                        trial,
                        count,
                        ns,
                        int(rss.read_text()),
                        dst.stat().st_size,
                    ]
                )
                log.flush()


if __name__ == "__main__":
    main()
