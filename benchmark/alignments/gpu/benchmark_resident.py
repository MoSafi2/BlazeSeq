"""Rotate fresh sort processes, measuring verified indexed output."""
import csv
import filecmp
import subprocess
import sys
from pathlib import Path
from statistics import median

from benchmark_encode import run
from test_encode import verify

MODES = ("cpu1", "gpu1", "gpu2", "resident1", "resident2")


def measure(folder, trials, sam, regions):
    if trials < 1:
        raise ValueError("Expected positive repetitions")
    with (folder / "resident.csv").open("w") as out:
        fields = ["mode", "trial", "wall_ns", "bam_bytes", "setup_ns",
                  "read_frame_ns", "sort_download_ns", "write_index_ns", "sort_only_ns",
                  "read_check_ns", "sort_ns", "assemble_ns", "marks_ns",
                  "compress_write_ns", "index_ns", "check_only_ns"]
        writer = csv.DictWriter(out, fields, lineterminator="\n")
        writer.writeheader()
        for trial in range(trials + 1):
            shift = trial % len(MODES)
            for mode in MODES[shift:] + MODES[:shift]:
                target = folder / (mode + ".bam")
                src = folder / "shuffled.bam"
                if mode.startswith("resident"):
                    cmd = [folder / "resident", src, target, mode[-1], "512"]
                else:
                    cmd = [folder / (mode[:-1] + "_sort"), src, target, "16"]
                    if mode.startswith("gpu"):
                        cmd.extend(["32", mode[-1]])
                lines, elapsed = run(cmd)
                if trial:
                    stages = dict(zip(lines[-2].split(","), lines[-1].split(","), strict=True))
                    writer.writerow(dict(mode=mode, trial=trial, wall_ns=elapsed,
                                         bam_bytes=target.stat().st_size, **stages))
                    out.flush()
    expected = None
    for mode in MODES:
        path = folder / (mode + ".bam")
        verify(path, folder / "input.raw")
        subprocess.run([sam, "quickcheck", "-v", path], check=True)
        counts = [subprocess.check_output([sam, "view", "-c", path, r], text=True).strip()
                  for r in regions]
        if expected is not None and counts != expected:
            raise ValueError("Indexed query mismatch")
        expected = counts
        if mode.startswith("resident"):
            for suffix in (".bam", ".bam.bai"):
                if not filecmp.cmp(folder / (mode + suffix),
                                    folder / ("gpu" + mode[-1] + suffix), shallow=False):
                    raise ValueError(f"{mode} differs from host-fed output {suffix}")
    print("BAM/BAI checks passed", expected)


def report(folder):
    with (folder / "resident.csv").open() as f:
        rows = list(csv.DictReader(f))
    for mode in MODES:
        samples = [r for r in rows if r["mode"] == mode]
        print(mode, {k[:-3]: round(median(int(s[k]) for s in samples)/1e6, 2)
                     for k, v in samples[0].items() if v and k.endswith("_ns")})


if __name__ == "__main__":
    root = Path(sys.argv[1])
    if len(sys.argv) > 2:
        measure(root, int(sys.argv[2]), sys.argv[3], sys.argv[4:])
    report(root)
