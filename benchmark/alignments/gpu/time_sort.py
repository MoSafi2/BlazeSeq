"""Time a fresh application process per invocation, outside container startup."""
import csv
import os
import subprocess
import sys
import time
from pathlib import Path


def run(tool, folder, out, trials):
    pb = tool == "pbrun"
    name = "parabricks" if pb else "blazeseq"
    if Path(tool).name == "samtools":
        name = "samtools"
    if name == "blazeseq" and "BLAZESEQ_SORT_ON_CPU" in os.environ:
        name = "cpu_comparator"
    profile = os.environ.get("PB_PROFILE", "defaults")
    if pb:
        name = {"legacy": "parabricks", "defaults": "parabricks_defaults",
                "gpuwrite": "parabricks_gpuwrite"}[profile]
    src = folder / "shuffled.bam"
    target = out / (name + ".bam")
    if pb:
        command = [tool, "bamsort", "--gpusort", "--in-bam", str(src), "--out-bam",
                   str(target), "--ref", str(folder / "hg.fa"), "--tmp-dir", str(out.resolve())]
        if profile == "legacy":
            command.extend(["--num-sort-threads", "16", "--num-zip-threads", "16",
                            "--mem-limit", "4"])
        if profile == "gpuwrite":
            command.extend(["--gpuwrite", "--gpuwrite-deflate-algo", "1"])
    elif name == "samtools":
        command = [tool, "sort", "-@", "15", "-l", "1", "--write-index",
                   "-o", f"{target}##idx##{target}.bai", str(src)]
    else:
        command = [tool, str(src), str(target), "16"]
    with (out / (name + "_sort.csv")).open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        stages = [] if pb or name == "samtools" else [
            "setup_ns", "read_frame_ns", "sort_download_ns", "write_index_ns", "sort_only_ns"
        ]
        writer.writerow(["trial", "process_ms", "bam_bytes", "bai_bytes", *stages])
        for trial in range(1, trials + 1):
            start = time.perf_counter_ns()
            result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            elapsed = (time.perf_counter_ns() - start) / 1e6
            (out / (name + str(trial) + ".log")).write_bytes(result.stdout)
            if result.returncode:
                raise RuntimeError(result.stdout.decode(errors="replace")[-800:])
            values = []
            if stages:
                lines = result.stdout.decode().splitlines()
                if lines[-2].split(",") != stages:
                    raise ValueError("Missing stage timings")
                values = list(map(int, lines[-1].split(",")))
            writer.writerow([trial, round(elapsed, 3), target.stat().st_size,
                             Path(str(target) + ".bai").stat().st_size, *values])
            stream.flush()


if __name__ == "__main__":
    run(sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3]), int(sys.argv[4]))
