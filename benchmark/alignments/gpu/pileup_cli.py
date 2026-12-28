"""Fresh-process controls for indexed synthetic BAMs made by datasets.py."""

import argparse
import csv
import os
import subprocess
import sys
import time


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable")
    parser.add_argument("bam")
    parser.add_argument("end", type=int)
    parser.add_argument("--trials", type=int, default=5)
    args = parser.parse_args()
    samtools = os.environ.get("SAMTOOLS", "samtools")
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["workload", "program", "trial", "ns"])
    for mode in ("coverage", "pileup"):
        command = [args.executable, args.bam, "ref", "1", str(args.end)]
        control = ["depth"]
        if mode == "pileup":
            command.append("--pileup")
            control = ["mpileup", "-B", "-Q", "0", "-A", "-x", "-d", "0"]
        commands = [
            ("cpu", [*command, "--cpu"]),
            ("gpu", command),
            (
                "samtools",
                [samtools, *control, "-aa", "-r", f"ref:1-{args.end}", args.bam],
            ),
        ]
        for trial in range(args.trials + 1):
            for j in range(len(commands)):
                name, cmd = commands[(trial + j) % len(commands)]
                start = time.perf_counter_ns()
                subprocess.run(cmd, stdout=subprocess.DEVNULL, check=True)
                ns = time.perf_counter_ns() - start
                if trial:
                    out.writerow([mode, name, trial, ns])


if __name__ == "__main__":
    main()
