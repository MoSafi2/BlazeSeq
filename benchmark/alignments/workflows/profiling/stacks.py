"""Resolve perf DWARF stacks including Mojo inline frames and preserve raw offsets."""

import collections
import csv
import re
import subprocess
import sys
from pathlib import Path

OUT = Path(__file__).parent
KGEN = "libKGENCompilerRTShared.so"
FRAME = re.compile(r"^\s*[0-9a-f]+ (.*?) \(([^()]+?)(?:\+0x([0-9a-f]+))?\)$")


def run(*args, **kwargs):
    return subprocess.check_output(args, text=True, errors="replace", **kwargs)


def symbolize(ips, directory):
    load = next(
        line
        for line in run("readelf", "-Wl", directory / "blaze").splitlines()
        if " LOAD " in line and " R E " in line
    ).split()
    delta = int(load[2], 16) - int(load[1], 16)
    lines = run(
        "llvm-addr2line",
        "-afiC",
        "-e",
        directory / "blaze",
        input="".join(f"{ip + delta:#x}\n" for ip in sorted(ips)),
    ).splitlines()
    info = {}
    for line in lines:
        if re.fullmatch("0x[0-9a-f]+", line):
            frames = info[int(line, 16) - delta] = []
        else:
            frames.append(line)
    assert set(info) == ips
    resolved = {}
    for ip, lines in info.items():
        labels = []
        for fn, loc in zip(lines[::2], lines[1::2]):
            fn = fn.split("[")[0].split("(")[0].split("::")[-1]
            loc = loc.split(" (discriminator")[0].split("/")[-1]
            labels.append(f"{fn}@{loc}" if fn != "??" else f"blaze+{ip:#x}")
        resolved[ip] = labels
    return resolved


def read(path):
    raw = run(
        "perf",
        "script",
        "--no-inline",
        "--no-demangle",
        "-i",
        path,
        "-F",
        "pid,tid,ip,sym,dso,dsoff,period",
    )
    ips = set()
    stacks = collections.Counter()
    for sample in raw.strip().split("\n\n"):
        header, *rows = sample.splitlines()
        pid, tid, period = map(int, header.replace("/", " ").split())
        frames = []
        for row in rows:
            match = FRAME.match(row)
            if not match:
                raise ValueError(row[:180])
            name, dso, offset = match.groups()
            lib = dso.split("/")[-1]
            if lib.startswith("perf-vdso"):
                lib = "vdso"
            ip = int(offset or "0", 16)
            if lib == "blaze":
                ips.add(ip)
            frames.append((lib, ip, name))
        if not frames:
            frames = [("unresolved", 0, "unresolved")]
        stacks["caller" if pid == tid else "worker", tuple(frames)] += 1
    symbols = symbolize(ips, path.parent)
    return stacks, symbols, period


def label(lib, ip, name, symbols):
    if lib == "blaze":
        return symbols[ip]
    if lib == KGEN and 0x26708 <= ip <= 0x26A33:
        return (
            [f"KGEN.poll+0x{ip:x}"]
            if ip in (0x2675A, 0x26744, 0x2670C)
            else ["KGEN.poll"]
        )
    if "system_clock3now" in name:
        return ["system_clock::now"]
    if name == "[unknown]":
        if lib == "vdso":
            return ["vDSO"]
        return [f"{lib}+{ip:#x}"]
    return [name.split("@@")[0].split("(")[0][:90]]


def classify(frames):
    lib, ip, name = frames[0]
    if lib.startswith("libdeflate"):
        return "libdeflate"
    if any(d == KGEN and a in (0x2675A, 0x26744, 0x2670C) for d, a, _ in frames):
        return "poll clock"
    if lib == KGEN and 0x26708 <= ip <= 0x26A33:
        return "poll loop"
    if lib == "vdso" or "system_clock3now" in name or "clock_gettime" in name:
        return "clock unlinked"
    if lib.startswith(("libKGEN", "libMDriver", "libAsyncRT")):
        return "runtime other"
    if lib == "blaze":
        return "executable"
    return "other"


def fold(path):
    stacks, symbols, period = read(path)
    count = sum(stacks.values())
    key = path.name.split(".clean")[0]
    folded = collections.Counter()
    detail = collections.Counter()
    for (thread, frames), n in stacks.items():
        labels = []
        for f in frames:
            for s in label(*f, symbols):
                if not labels or labels[-1] != s:
                    labels.append(s)
            if labels[-1] in ("start_thread", "__libc_start_main", "_start"):
                break
        group = classify(frames)
        if group == "executable":
            chain = " ".join(labels)
            for pattern, category in [
                ("read_into@bgzf.mojo:406", "inflated copy"),
                ("read_into@bgzf.mojo:426", "inflated copy"),
                ("_memcpy_impl@", "other copy"),
                ("_next_body@reader.mojo", "view framing"),
                ("scan@decode.mojo", "bounds scan"),
                ("frame@batch.mojo", "batch framing"),
                ("row@batch.mojo", "batch row"),
                ("add@blaze.mojo", "consumer"),
                ("next_view@reader.mojo", "next view other"),
            ]:
                if pattern in chain:
                    group = category
                    break
        detail[
            thread,
            group,
            frames[0][0],
            hex(frames[0][1]),
            labels[0],
            " > ".join(labels[:12]),
        ] += n
        compact = [s.replace(";", " ").split("@")[0] for s in reversed(labels)]
        folded[";".join([thread] + compact)] += n
    with (path.parent / (key + ".tsv")).open("w") as out:
        writer = csv.writer(out, delimiter="\t")
        for parts, n in detail.most_common():
            writer.writerow([n, *parts])
    with (path.parent / (key + ".folded")).open("w") as out:
        for stack, n in folded.most_common():
            print(stack, n, file=out)
    print(key, count, round(count * period / 1e9, 3), flush=True)


if __name__ == "__main__":
    for arg in sys.argv[1:]:
        fold(Path(arg))
