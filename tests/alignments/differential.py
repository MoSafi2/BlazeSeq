"""Compare complete logical rows in lockstep. Fail on mismatches and short reads."""

import argparse
from contextlib import ExitStack
from itertools import zip_longest
import re
import struct
import subprocess
from pathlib import Path
import tempfile

from common import BIN, FIX, command, digest, metadata, save
from datasets import generate

FIELDS = "QNAME FLAG RNAME POS MAPQ CIGAR RNEXT PNEXT TLEN SEQ QUAL".split()
DRIVERS = {
    "htslib": "htslib",
    "noodles": "noodles",
    "dump": "blaze",
    "dump-view": "blaze",
    "dump-owned": "blaze",
    "dump-record": "blaze",
    "dump-decoded": "blaze",
}
VALID = [
    "reads.sam",
    "reads.sam.bgz",
    "reads.bam",
    "indexed.sam",
    "indexed.sam.bgz",
    "indexed.bam",
    "edges.bam",
    "long.bam",
]


def number(value):
    # Round to single precision, then use HTSlib's SAM text precision.
    return format(struct.unpack("f", struct.pack("f", float(value)))[0], ".6g")


def parse_tag(field):
    name, kind, value = field.split(b":", 2)
    if kind == b"B":
        sub, *items = value.split(b",")
        value = (sub, tuple(map(number if sub == b"f" else int, items)))
    elif kind == b"f":
        value = number(value)
    elif kind == b"i":
        value = int(value)
    return name, kind, value


def record(line, driver):
    parts = line.rstrip(b"\n").split(b"\t")
    if len(parts) < 11 + (driver == "noodles"):
        raise ValueError(f"{driver}: incomplete output {line[:100]!r}")
    if driver == "noodles":
        tlen = parts.pop(0)
        parts[8] = tlen
    if parts[6] == b"=":
        parts[6] = parts[2]
    fields = dict(zip(FIELDS, parts[:11]))
    tags = []
    for raw in parts[11:]:
        name, kind, value = parse_tag(raw)
        # Native views retain CG. Ignore only an exact encoding of the logical long CIGAR.
        if (
            name == b"CG"
            and kind == b"B"
            and value[0] == b"I"
            and len(value[1]) > 65535
            and driver in ("dump-view", "dump-owned", "dump-record")
        ):
            cigar = b"".join(
                str(x >> 4).encode() + b"MIDNSHP=X"[x & 15 : (x & 15) + 1]
                for x in value[1]
            )
            if cigar == fields["CIGAR"]:
                continue
        tags.append((name, kind, value))
    fields["tags"] = sorted(tags)
    return fields


def rows(stream, driver):
    for line in stream:
        if line.startswith(b"@"):
            if line.startswith(b"@SQ\t"):
                fields = dict(
                    v.split(b":", 1) for v in line.rstrip(b"\n").split(b"\t")[1:]
                )
                yield {"SN": fields[b"SN"], "LN": int(fields[b"LN"])}
            continue
        yield record(line, driver)


def compare(streams):
    count = refs = tags = 0
    for group in zip_longest(*(rows(s, d) for d, s in streams.items())):
        expected = group[0]
        for driver, actual in zip(streams, group):
            if actual is None or expected is None:
                raise ValueError(
                    f"unequal EOF after {count} records, present: {[d for d,v in zip(streams,group) if v is not None]}"
                )
            if actual != expected:
                key = next(k for k in expected if expected[k] != actual.get(k))
                left, right = actual.get(key), expected[key]
                if key == "tags" and left is not None:
                    left, right = next(
                        (x, y) for x, y in zip_longest(left, right) if x != y
                    )
                if isinstance(left, bytes) and isinstance(right, bytes):
                    offset = next(
                        i for i, (x, y) in enumerate(zip_longest(left, right)) if x != y
                    )
                    key += f" at byte {offset}"
                    left, right = (
                        left[offset : offset + 60],
                        right[offset : offset + 60],
                    )
                raise ValueError(
                    f"{driver}, record {count+1}, reference {refs}, {key}: {repr(left)[:180]} != {repr(right)[:180]}"
                )
        if "SN" in expected:
            refs += 1
        else:
            count += 1
            tags += len(expected["tags"])
    return dict(records=count, references=refs, tags=tags)


def _compare_streams(commands, compare_fn):
    with ExitStack() as stack:
        processes = {}
        try:
            for driver, cmd in commands.items():
                proc = subprocess.Popen(cmd, stdout=subprocess.PIPE)
                processes[driver] = proc
                stack.enter_context(proc.stdout)
            result = compare_fn({driver: p.stdout for driver, p in processes.items()})
            for driver, p in processes.items():
                if p.wait():
                    raise RuntimeError(f"{driver} failed with {p.returncode}")
            return result
        finally:
            for proc in processes.values():
                if proc.poll() is None:
                    proc.kill()
                proc.wait()


def differential(path, workers):
    return _compare_streams(
        {
            driver: command(
                reader, path, driver if reader == "blaze" else "dump", workers
            )
            for driver, reader in DRIVERS.items()
        },
        compare,
    )


def compare_pileup(streams):
    # Compare in lockstep so a whole-genome pileup never accumulates in RAM.
    count = 0
    for expected, actual in zip_longest(streams["htslib"], streams["blaze"]):
        count += 1
        if expected != actual:
            raise ValueError(f"pileup entry {count}: {expected!r} != {actual!r}")
    return count


def overlaps(row, region):
    name, start, end = region
    if row["RNAME"] != name.encode():
        return False
    pos = int(row["POS"]) - 1
    span = (
        0
        if int(row["FLAG"]) & 4
        else sum(map(int, re.findall(rb"(\d+)[MDN=X]", row["CIGAR"])))
    )
    return pos < end and pos + max(span, 1) > start


def queries(workers):
    # Independent sequential HTSlib scan and half-open overlap predicate.
    regions = [
        ("chr1", i, i + 1)
        for i in (
            0,
            4,
            5,
            16383,
            16384,
            20010,
            20011,
            30002,
            39999,
            40000,
            49999,
            50000,
        )
    ]
    regions.extend([("chr2", 99, 100), ("chr1", 0, 10), ("chr1", 0, 5)])
    args = [str(value) for region in regions for value in region]
    checks = []
    for name in ("indexed.bam", "indexed.sam.bgz"):
        path = FIX / name
        source = subprocess.check_output(command("htslib", path, "dump")).splitlines()
        records = [
            record(line, "htslib") for line in source if not line.startswith(b"@")
        ]
        expected = [[r for r in records if overlaps(r, region)] for region in regions]
        expected.append(
            [r for r in records if any(overlaps(r, region) for region in regions)]
        )
        expected.append([r for r in records if r["RNAME"] == b"*"])
        indexes = [Path(str(path) + suffix) for suffix in (".bai", ".csi")] + ["build"]
        if name.endswith(".bgz"):
            indexes.append(FIX / "indexed.noodles.csi")
        for index in indexes:
            lines = subprocess.check_output(
                [BIN / "regions", path, str(workers), index, *args], timeout=30
            ).splitlines()
            actual = []
            group = []
            for line in lines:
                if line == b"#":
                    actual.append(group)
                    group = []
                else:
                    group.append(record(line, "dump-view"))
            if group or actual != expected:
                raise ValueError(
                    f"{path} {index}: indexed results differ from sequential scan"
                )
            checks.append(
                dict(
                    path=path,
                    index=index,
                    queries=len(expected),
                    hits=sum(map(len, expected)),
                )
            )
    return checks


def malformed(tmp, workers):
    cases = {"truncated": FIX / "truncated.bam"}
    sample = (FIX / "reads.sam").read_bytes()
    for name, before, after in [
        ("flag", b"\t97\t", b"\tbad\t"),
        ("cigar", b"1S2M", b"1S2Q"),
        ("tag", b"NM:i:1", b"NM:i:z"),
        ("quality", b"!+5?I", b"!+5?"),
    ]:
        path = tmp / f"{name}.sam"
        path.write_bytes(sample.replace(before, after))
        cases[name] = path
    corrupted = bytearray((FIX / "reads.bam").read_bytes())
    size = int.from_bytes(corrupted[16:18], "little") + 1
    corrupted[size - 8] ^= 1
    cases["crc"] = tmp / "crc.bam"
    cases["crc"].write_bytes(corrupted)
    result = {}
    for name, path in cases.items():
        result[name] = {}
        for driver, reader in DRIVERS.items():
            try:
                p = subprocess.run(
                    command(
                        reader, path, driver if reader == "blaze" else "dump", workers
                    ),
                    stdout=subprocess.DEVNULL,
                    stderr=subprocess.PIPE,
                    timeout=10,
                )
                status = "accepted" if p.returncode == 0 else "rejected"
                if (
                    reader == "blaze"
                    and p.returncode
                    and (p.returncode != 1 or b"Unhandled exception" not in p.stderr)
                ):
                    status = "driver failure"
                if p.returncode < 0 or p.returncode == 101:
                    status = "crash"
                result[name][driver] = dict(
                    status=status,
                    code=p.returncode,
                    error=p.stderr.decode(errors="replace")[-512:],
                )
            except subprocess.TimeoutExpired:
                result[name][driver] = dict(status="timeout")
        print(name, {k: v["status"] for k, v in result[name].items()})
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths", type=Path, nargs="*")
    parser.add_argument(
        "--suite",
        choices=["records", "malformed", "queries", "pileup", "all"],
        default="all",
    )
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--out", type=Path, default=BIN / "correctness.json")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("workers must be positive")
    result = dict(build=metadata(), workers=args.workers, inputs={}, errors=[])
    with tempfile.TemporaryDirectory() as directory:
        tmp = Path(directory)
        if args.suite in ("records", "all"):
            if not args.paths:
                rich = tmp / "rich.sam"
                generate(rich, 128, 67, 150, True)
                args.paths = [FIX / p for p in VALID] + [rich]
            for path in args.paths:
                try:
                    stats = differential(path, args.workers)
                    result["inputs"][str(path)] = dict(stats, sha256=digest(path))
                    print(path, stats)
                except (RuntimeError, ValueError) as err:
                    result["errors"].append(f"{path}: {err}")
        if args.suite in ("pileup", "all"):
            paths = args.paths if args.suite == "pileup" else []
            result["pileup"] = {}
            for path in paths or [FIX / p for p in VALID]:
                try:
                    count = _compare_streams(
                        {
                            driver: command(driver, path, "pileup", args.workers)
                            for driver in ("htslib", "blaze")
                        },
                        compare_pileup,
                    )
                    result["pileup"][str(path)] = dict(
                        entries=count, sha256=digest(path)
                    )
                    print(path, count, "pileup entries")
                except (RuntimeError, ValueError) as err:
                    result["errors"].append(f"{path}: {err}")
        if args.suite in ("queries", "all"):
            try:
                result["queries"] = queries(args.workers)
                print(
                    "Verified",
                    sum(q["queries"] for q in result["queries"]),
                    "indexed queries",
                )
            except (ValueError, subprocess.SubprocessError) as err:
                result["errors"].append(str(err))
        if args.suite in ("malformed", "all"):
            result["malformed"] = malformed(tmp, args.workers)
            for name, results in result["malformed"].items():
                for driver, entry in results.items():
                    if entry["status"] in ("timeout", "crash") or (
                        DRIVERS[driver] == "blaze" and entry["status"] != "rejected"
                    ):
                        result["errors"].append(f"{name}: {driver} {entry['status']}")
    save(args.out, result)
    if result["errors"]:
        raise SystemExit("\n".join(result["errors"]))


if __name__ == "__main__":
    main()
