"""Measure primary BAM-to-FASTQ conversion and compare final files exactly."""
import csv
import filecmp
from itertools import groupby, zip_longest
import os
import subprocess
import sys
import tempfile
from pathlib import Path
from statistics import median
from time import perf_counter_ns


def grouped_fastq(stream):
    def records():
        for name in stream:
            seq, plus, quality = stream.readline(), stream.readline(), stream.readline()
            if not name.startswith(b"@") or plus != b"+\n" or not quality or len(seq) != len(quality):
                raise ValueError("Malformed FASTQ")
            yield name, seq, quality

    for name, group in groupby(records(), key=lambda row: row[0]):
        yield name, sorted(group)


def verify_peer(reference, peer):
    # samtools can put READ1 before READ2 inside a consecutive QNAME group.
    if filecmp.cmp(reference, peer, shallow=False):
        return
    with reference.open("rb") as a, peer.open("rb") as b:
        for x, y in zip_longest(grouped_fastq(a), grouped_fastq(b)):
            if x != y:
                raise ValueError("samtools FASTQ differs beyond within-name ordering")


def measure(binary, bam, prefix, trials, out):
    tool = os.environ.get("SAMTOOLS", "samtools")
    with tempfile.TemporaryDirectory(dir=out) as directory:
        target = Path(directory) / "reads"
        csv_path = out / f"{prefix}_convert.csv"
        with csv_path.open("w") as log:
            subprocess.run([binary, bam, target, str(trials), os.getenv("WINDOW_KIB", "32768")],
                           stdout=log, check=True)
        reference = target.with_suffix(".cpu.fq")
        if not filecmp.cmp(reference, target.with_suffix(".gpu.fq"), shallow=False):
            raise ValueError("CPU and GPU FASTQ differ")
        n = reference.stat().st_size
        with csv_path.open() as log:
            if any(int(r["bytes"]) != n for r in csv.DictReader(log)):
                raise ValueError("Output lengths disagree")
        peer = target.with_suffix(".samtools.fq")
        with (out / f"{prefix}_samtools.csv").open("w") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            writer.writerow(["workers", "trial", "bytes", "wall_ns"])
            for trial in range(trials + 1):
                for i in range(4):
                    workers = (1, 4, 8, 16)[(trial+i) % 4]
                    cmd = [tool, "fastq", "-@", str(workers-1), "-n", "-F", "2304", bam]
                    start = perf_counter_ns()
                    with peer.open("wb") as stream:
                        subprocess.run(cmd, check=True, stdout=stream, stderr=subprocess.PIPE)
                    ns = perf_counter_ns() - start
                    if peer.stat().st_size != n:
                        raise ValueError("samtools output length differs. Check mate grouping.")
                    if trial:
                        writer.writerow([workers, trial, n, ns])
        verify_peer(reference, peer)


def report(out):
    for path in sorted(out.glob("*_convert.csv")):
        name = path.stem.removesuffix("_convert")
        with path.open() as handle:
            rows = list(csv.DictReader(handle))
        with (out / f"{name}_samtools.csv").open() as handle:
            peer = list(csv.DictReader(handle))
        print(name, rows[0]["bytes"], "bytes")
        print("workers CPU_file GPU_file CPU_null GPU_null samtools_file speedup")
        for w in ("1", "4", "8", "16"):
            groups = [[r for r in rows if (r["workers"], r["sink"], r["mode"]) == (w, sink, mode)]
                      for sink in ("file", "null") for mode in ("cpu", "gpu")]
            groups.append([r for r in peer if r["workers"] == w])
            if len({len(group) for group in groups}) != 1:
                raise ValueError("Incomplete trials")
            times = [median(int(r["wall_ns"]) for r in group)/1e6 for group in groups]
            print(w, *(f"{v:.2f}" for v in times), f"{times[0]/times[1]:.2f}x")


if __name__ == "__main__":
    if len(sys.argv) >= 3:
        root = Path(sys.argv[1])
        trials = int(os.getenv("TRIALS", "7"))
        print(subprocess.check_output([os.getenv("SAMTOOLS", "samtools"), "--version"],
                                      text=True).splitlines()[0])
        measure(sys.argv[2], Path(os.getenv("DATA", ".pixi/alignment-suite/data")) /
                "synthetic.bam", "synthetic", trials, root)
        if len(sys.argv) > 3:
            measure(sys.argv[2], sys.argv[3], "hg", trials, root)
    else:
        root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent / "results/fastq"
    report(root)
