"""Fresh CLI invocations in a running environment, excluding Docker startup."""
import csv
import subprocess
import sys
import time
from pathlib import Path


def run(exe, inputs, out, trials):
    pb = exe == "pbrun"
    name = "parabricks" if pb else "blazeseq"
    with (out / (name + ".csv")).open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["dataset", "threads", "trial", "wall_ns", "bytes"])
        for src in sorted(inputs.glob("*.bam")):
            prefix = out / (src.stem + "_" + name)
            for trial in range(trials + 1):
                for i in range(4):
                    w = (1, 4, 8, 16)[(trial+i) % 4]
                    if pb:
                        cmd = [exe, "bam2fq", "--in-bam", str(src), "--out-prefix", str(prefix),
                               "--num-threads", str(w), "--out-suffixO", "_o1.fq.gz",
                               "--out-suffixO2", "_o2.fq.gz", "--out-suffixS", "_single.fq.gz"]
                    else:
                        cmd = [exe, str(src), str(prefix), str(w)]
                    start = time.perf_counter_ns()
                    result = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
                    duration = time.perf_counter_ns() - start
                    if result.returncode:
                        print(result.stdout.decode(errors="replace")[-2000:], file=sys.stderr)
                        raise RuntimeError("Conversion failed")
                    if not trial:
                        (out / (name + "_" + src.stem + "_" + str(w) + ".log")).write_bytes(result.stdout)
                    size = sum(p.stat().st_size for p in out.glob(prefix.name + "*") if p.is_file())
                    if not size:
                        raise ValueError("No FASTQ output")
                    if trial:
                        writer.writerow([src.stem, w, trial, duration, size])
                        stream.flush()


if __name__ == "__main__":
    run(sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3]), int(sys.argv[4]))
