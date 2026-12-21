"""Shared paths and native driver protocol. Run from the repository root."""

import hashlib
import json
import subprocess
from pathlib import Path

ROOT = Path("benchmark/alignments")
BIN = Path(".pixi/alignment-suite")
DATA = BIN / "data"
TOOLS = BIN / "samtools-1.25"
FIX = Path("tests/test_data/alignment")
READERS = ("htslib", "noodles", "blaze")


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def command(reader, path, mode, workers=1):
    if not str(path).endswith((".sam", ".bam", ".sam.bgz")):
        raise ValueError(f"Expected .sam, .sam.bgz or .bam: {path}")
    if reader == "htslib":
        return [BIN / "hts", path, str(workers), "decode" if mode == "full" else mode]
    exe = BIN / "rust/release/suite" if reader == "noodles" else BIN / "blaze"
    return [exe, path, mode, str(workers)]


def output(*args):
    return subprocess.check_output(args, text=True).strip()


def sources():
    inputs = [
        *Path("blazeseq").rglob("*.mojo"),
        *(ROOT / "suite").glob("*.mojo"),
        ROOT / "suite/measure.c",
        ROOT / "readers/hts.cpp",
        ROOT / "readers/src/bin/suite.rs",
        ROOT / "readers/Cargo.toml",
        ROOT / "readers/Cargo.lock",
        Path("pixi.lock"),
    ]
    h = hashlib.sha256()
    for path in sorted(inputs):
        h.update(str(path).encode())
        h.update(digest(path).encode())
    return h.hexdigest()


def metadata():
    build = json.loads((BIN / "build.json").read_text())
    if build["sources"] != sources():
        raise RuntimeError("Reader sources changed. Run pixi run alignment-build.")
    for name, sha in build["binaries"].items():
        if digest(BIN / name) != sha:
            raise RuntimeError("Driver changed. Run pixi run alignment-build.")
    return build


def save(path, result):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(result, indent=2, default=str) + "\n")
