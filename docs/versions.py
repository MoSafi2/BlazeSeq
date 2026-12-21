"""Resolve immutable documentation inputs and validate a Pages bundle."""

import json
from pathlib import Path
import re
import subprocess
import sys


def stable_tag(releases):
    # v0.4 predates this handbook. Never bootstrap from that release.
    candidates = {}
    for item in releases:
        if item["draft"] or item["prerelease"]:
            continue
        tag = item["tag_name"]
        match = re.fullmatch(r"v(\d+)\.(\d+)(?:\.(\d+))?", tag)
        if match:
            candidates[tuple(map(int, match.groups("0")))] = tag
    version = max(candidates, default=(0, 0, 0))
    return candidates[version] if version > (0, 4, 0) else ""


def revisions(releases, main, resolve):
    tag = stable_tag(releases)
    return {
        "stable": resolve(tag) if tag else main,
        "development": main,
        "release": tag,
    }


def verify_bundle(root):
    data = json.loads((root / "versions.json").read_text())
    for name, folder in (("stable", root), ("development", root / "dev")):
        if not re.fullmatch("[0-9a-f]{40}", data[name]):
            raise ValueError(f"Invalid revision for {name}")
        for retired in ("python", "api/python"):
            if (folder / retired).exists():
                raise ValueError(f"Unexpected {name} page {retired}")
        for page in (
            "index.html",
            "api/index.html",
            "overview/index.html",
            "reading/index.html",
            "formats/index.html",
            "device-batches/index.html",
            "formats/fastq/index.html",
            "pagefind/pagefind.js",
        ):
            if not (folder / page).is_file():
                raise ValueError(f"Missing {name} file {page}")
        if data[name][:10] not in (folder / "index.html").read_text():
            raise ValueError(f"Mismatched {name} build")
    if not data["release"] and data["stable"] != data["development"]:
        raise ValueError("Preview revisions must agree")


def git(ref):
    return subprocess.check_output(
        ["git", "rev-parse", "--verify", ref + "^{commit}"], text=True
    ).strip()


if __name__ == "__main__":
    if sys.argv[1] == "resolve":
        releases = [item for page in json.load(sys.stdin) for item in page]
        result = revisions(releases, git("HEAD"), lambda tag: git("refs/tags/" + tag))
        Path("versions.json").write_text(json.dumps(result) + "\n")
        for key, value in result.items():
            print(f"{key}={value}")
    else:
        verify_bundle(Path(sys.argv[1]))
