"""Index the Pixi-selected rapidgzip release for native rattler-build tests."""
import hashlib
import json
from pathlib import Path
import sys
import urllib.request

DIGESTS = {
    "linux-64": "0e183b75a6ee69b38b636277a76bda1f0441a2a9898c39cde7311b961a86dd75",
    "linux-aarch64": "8f6c2d386652fbb943838aca78d318bacc6466d81e84def21f3a4aedca5d1235",
    "osx-arm64": "6e4908e01fd036a05b5726defcaecdf71828ba4c46d9ac976bf32e811699fb0a",
}


def main():
    meta = next((Path(sys.prefix) / "conda-meta").glob("rapidgzip-mojo-0.2.0-*.json"))
    package = json.loads(meta.read_text())
    target = package["subdir"]
    root = Path(".pixi/rapid-channel")
    archive = root / target / package["fn"]
    archive.parent.mkdir(parents=True, exist_ok=True)
    if not archive.exists():
        urllib.request.urlretrieve(package["url"], archive)
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    if digest != DIGESTS[target]:
        archive.unlink()
        raise ValueError("Unexpected rapidgzip archive digest")
    record = {key: package[key] for key in
              ("name", "version", "build", "build_number", "depends", "subdir", "license")}
    record.update(sha256=digest, size=archive.stat().st_size)
    for subdir in ("noarch", target):
        directory = root / subdir
        directory.mkdir(exist_ok=True)
        index = {"info": {"subdir": subdir}, "packages": {},
                 "packages.conda": {archive.name: record} if subdir == target else {}}
        (directory / "repodata.json").write_text(json.dumps(index))


if __name__ == "__main__":
    main()
