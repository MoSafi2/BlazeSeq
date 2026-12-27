"""Time the host-resident BGZF encoder and the fresh indexed sort separately."""
import csv
import subprocess
import sys
import time
from pathlib import Path
from statistics import median

from test_encode import verify


def run(cmd):
    start = time.perf_counter_ns()
    lines = subprocess.check_output(cmd, text=True).splitlines()
    return lines, time.perf_counter_ns() - start


def encode(folder, raw, trials):
    path = folder / "test.bgz"
    settings = [("cpu", workers, 1) for workers in (1, 4, 8, 16)]
    settings += [("gpu", blocks, 1) for blocks in (64, 256, 512, 1024)]
    settings.append(("gpu", 512, 2))
    with (folder / "encode.csv").open("w") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(["backend", "workers_or_blocks", "level_or_algo", "trial",
                         "input_bytes", "setup_ns", "stream_ns", "output_bytes"])
        for backend, width, level in settings:
            arg = width if backend == "cpu" else width // 16
            rows, _ = run([folder / "encode", raw, path, backend, str(arg),
                           str(level), str(trials)])
            verify(path, raw)
            for row in rows[1:]:
                writer.writerow([backend, width, level, *row.split(","), path.stat().st_size])
            out.flush()


def sort(folder, src, raw, trials, sam, regions):
    settings = [("cpu", 16, 1), ("gpu", 512, 1), ("gpu", 512, 2)]
    with (folder / "indexed.csv").open("w") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(["backend", "workers_or_blocks", "level_or_algo", "trial",
                         "wall_ns", "setup_ns", "read_frame_ns", "sort_download_ns",
                         "write_index_ns", "sort_only_ns", "bam_bytes", "bai_bytes"])
        for trial in range(trials + 1):
            shift = trial % len(settings)
            for backend, width, level in settings[shift:] + settings[:shift]:
                path = folder / f"{backend}{level}.bam"
                cmd = [folder / (backend + "_sort"), src, path, "16"]
                if backend == "gpu":
                    cmd.extend([str(width // 16), str(level)])
                lines, elapsed = run(cmd)
                if trial:
                    writer.writerow([backend, width, level, trial, elapsed,
                                     *lines[-1].split(","), path.stat().st_size,
                                     Path(str(path)+".bai").stat().st_size])
                    out.flush()
    expected = None
    for backend, _, level in settings:
        path = folder / f"{backend}{level}.bam"
        verify(path, raw)
        subprocess.run([sam, "quickcheck", "-v", path], check=True)
        counts = [subprocess.check_output([sam, "view", "-c", path, region], text=True).strip()
                  for region in regions]
        if expected is not None and counts != expected:
            raise ValueError("BAI query mismatch")
        expected = counts
    print("All indexed outputs verified, counts", expected)


def report(folder):
    for name in ("encode", "indexed"):
        groups = {}
        with (folder / (name + ".csv")).open() as f:
            for row in csv.DictReader(f):
                key = (row["backend"], row["workers_or_blocks"], row["level_or_algo"])
                groups.setdefault(key, []).append(row)
        print(name, "stream or indexed write ms, total ms, MB")
        for key, rows in groups.items():
            stream = "stream_ns" if name == "encode" else "write_index_ns"
            total = [int(r["setup_ns"])+int(r[stream]) if name == "encode"
                     else int(r["wall_ns"]) for r in rows]
            size = rows[0].get("output_bytes") or rows[0]["bam_bytes"]
            print(*key, round(median(int(r[stream]) for r in rows)/1e6, 2),
                  round(median(total)/1e6, 2), round(int(size)/1e6, 2))


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    if len(sys.argv) > 2:
        raw = folder / "input.raw"
        encode(folder, raw, int(sys.argv[3]))
        sort(folder, Path(sys.argv[2]), raw, int(sys.argv[3]), sys.argv[4], sys.argv[5:])
    report(folder)
