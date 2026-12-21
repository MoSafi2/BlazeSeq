"""Measure throughput and process CPU seconds for reader stages on Linux."""

import argparse
import csv
import os
from pathlib import Path
import re
import resource
import subprocess
import sys
import tempfile
import time
from compare import BODY, FULL, FILES, PB_HASH, check_file

P = (0, 2, 4, 6, 8, 10, 12, 14)
MIXED = P + (16, 17, 18, 19)
HZ = os.sysconf("SC_CLK_TCK")


def sample(pid):
    fields = Path(f"/proc/{pid}/stat").read_text().rsplit(")", 1)[1].split()
    return time.monotonic(), (int(fields[11]) + int(fields[12])) / HZ


def pacbio(path, exe, workers, tmp):
    cmd = [
        "stdbuf",
        "-oL",
        exe,
        "bench",
        "--bgzf-threads",
        str(workers),
        "--decode-threads",
        str(workers),
        path,
    ]
    times = {}
    with subprocess.Popen(
        cmd, stdout=subprocess.PIPE, text=True, env=dict(os.environ, TMPDIR=tmp)
    ) as p:
        for line in p.stdout:
            print(line.rstrip(), file=sys.stderr, flush=True)
            if line.startswith("--- BamRawReader (pipeline") or line.startswith(
                "--- BamRecordReader (bgzf="
            ):
                start, cpu = sample(p.pid)
            if line.startswith(
                ("pipeline_raw_read(", f"record_reader(bgzf={workers},")
            ):
                end, used = sample(p.pid)
                match = re.search(r": (\d+) records, .*?([\d.]+) sec,", line)
                n, secs = int(match[1]), float(match[2])
                if abs(end - start - secs) > 0.05 + 0.03 * secs or used <= cpu:
                    raise RuntimeError(f"Timer boundary mismatch {end-start} vs {secs}")
                mode = "raw" if line.startswith("pipeline") else "full"
                times[mode] = (n, secs, used - cpu)
        if p.wait() or set(times) != {"raw", "full"}:
            raise RuntimeError(cmd)
    return times


def child_cpu():
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    return r.ru_utime + r.ru_stime


def native(path, exe, workers):
    env = dict(
        os.environ, LD_LIBRARY_PATH=str(Path(".pixi/envs/default/lib").resolve())
    )
    times = {}
    for mode in ("raw", "full"):
        cmd = [exe, path, str(workers), mode]
        cpu = child_cpu()
        start = time.monotonic()
        output = subprocess.check_output(cmd, env=env)
        secs = time.monotonic() - start
        used = child_cpu() - cpu
        n, total = map(int, output.split())
        if total != (FULL if mode == "full" else BODY)[path.name]:
            raise RuntimeError(cmd)
        times[mode] = (n, secs, used)
    return times


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("bin", type=Path)
    parser.add_argument("--part", choices=["pbsamoa", "native"], required=True)
    args = parser.parse_args()
    for name in BODY:
        check_file(args.inputs / name, FILES[name][0])
    write = csv.writer(sys.stdout, lineterminator="\n").writerow
    write(
        [
            "trial",
            "file",
            "reader",
            "mode",
            "allowed_cpus",
            "bgzf_workers",
            "decode_workers",
            "records",
            "seconds",
            "cpu_seconds",
        ]
    )
    if args.part == "pbsamoa":
        check_file(args.bin / "pbsamoa", PB_HASH)
        cases = [("pbsamoa", 2, P), ("pbsamoa", 4, MIXED)]
    else:
        cases = [(r, 4, P) for r in ("blaze", "noodles", "biod")]
    with tempfile.TemporaryDirectory() as tmp:
        for i in range(3):
            for name in BODY:
                for reader, w, cpus in cases[i:] + cases[:i]:
                    os.sched_setaffinity(0, cpus)
                    path = args.inputs / name
                    exe = args.bin / reader
                    if reader == "pbsamoa":
                        times = pacbio(path, exe, w, tmp)
                    else:
                        times = native(path, exe, w)
                    for mode, (n, wall, cpu) in times.items():
                        if n != FILES[name][2]:
                            raise RuntimeError(name)
                        decode = w if reader == "pbsamoa" and mode == "full" else 0
                        write(
                            [
                                i + 1,
                                name,
                                reader,
                                mode,
                                len(cpus),
                                w,
                                decode,
                                n,
                                wall,
                                cpu,
                            ]
                        )
                        sys.stdout.flush()


if __name__ == "__main__":
    main()
