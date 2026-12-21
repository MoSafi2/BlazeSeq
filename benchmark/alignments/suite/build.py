"""Build the native runners once, outside measurement."""

import os
import shlex
import subprocess
import tomllib

from common import BIN, ROOT, TOOLS, digest, output, save, sources


def main():
    BIN.mkdir(exist_ok=True, parents=True)
    readers = ROOT / "readers"
    h = os.environ.get("HTSLIB_DIR")
    if not h and (TOOLS / "htslib-1.25/libhts.a").is_file():
        h = str(TOOLS / "htslib-1.25")
    if h:
        libs = [
            f"-I{h}",
            f"{h}/libhts.a",
            "-ldeflate",
            "-lz",
            "-lbz2",
            "-llzma",
            "-lm",
            "-pthread",
        ]
    else:
        libs = shlex.split(output("pkg-config", "--cflags", "--libs", "htslib"))
    commands = [
        [
            "cc",
            "-Wall",
            "-Werror",
            "-O2",
            ROOT / "suite/measure.c",
            "-o",
            BIN / "measure",
        ],
        [
            "g++",
            "-std=c++17",
            "-Wall",
            "-Werror",
            "-O3",
            readers / "hts.cpp",
            *libs,
            "-o",
            BIN / "hts",
        ],
        [
            "cargo",
            "build",
            "--locked",
            "--release",
            "--bin",
            "suite",
            "--manifest-path",
            readers / "Cargo.toml",
            "--target-dir",
            BIN / "rust",
        ],
        [
            "pixi",
            "run",
            "mojo",
            "build",
            "--Werror",
            "-I",
            ".",
            ROOT / "suite/blaze.mojo",
            "-o",
            BIN / "blaze",
        ],
        [
            "pixi",
            "run",
            "mojo",
            "build",
            "--Werror",
            "-I",
            ".",
            ROOT / "suite/regions.mojo",
            "-o",
            BIN / "regions",
        ],
    ]
    fingerprint = sources()
    for cmd in commands:
        subprocess.run(cmd, check=True)
    if sources() != fingerprint:
        raise RuntimeError("Source changed during build. Rebuild before measuring.")
    versions = {
        p["name"]: p["version"]
        for p in tomllib.loads((readers / "Cargo.lock").read_text())["package"]
        if p["name"].startswith("noodles-")
    }
    save(
        BIN / "build.json",
        dict(
            sources=fingerprint,
            revision=output("git", "rev-parse", "HEAD"),
            status=output("git", "status", "--short"),
            commands=commands,
            mojo=output("pixi", "run", "mojo", "--version"),
            rust=output("rustc", "--version"),
            cpp=output("g++", "--version").splitlines()[0],
            htslib=output(BIN / "hts", "--version"),
            noodles=versions,
            binaries={
                str(p): digest(BIN / p)
                for p in ("blaze", "regions", "hts", "measure", "rust/release/suite")
            },
        ),
    )


if __name__ == "__main__":
    main()
