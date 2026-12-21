"""Build the handbook from clean generated content inside the Pixi docs environment."""

import argparse
import json
import os
import re
from pathlib import Path
import shutil
import subprocess

from reference import generate
from verify import check_site, check_readmes

SITE = Path("docs/site")


def run(*cmd, cwd="."):
    subprocess.run(cmd, check=True, cwd=cwd)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--serve", action="store_true")
    parser.add_argument(
        "--baseline",
        action="store_true",
        help="write the reviewed documentation gap list",
    )
    options = parser.parse_args()
    revision = os.environ.setdefault(
        "DOCS_REV",
        subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
    )
    src = Path("docs/src")
    src.mkdir(exist_ok=True)
    raw = src / "blazeseq.json"
    run("pixi", "run", "mojo", "doc", "-o", raw, "blazeseq")

    # Keep compiler output intact. Modo 0.11 rejects these metadata keys.
    def compatible(obj):
        for key in ("isStabilityTracked", "isStable", "sinceVersion"):
            obj.pop(key, None)
        # The compiler supplies the throwing convention separately from the
        # display signature. Preserve it even for overloads without raisesDoc.
        if obj.get("raises") and "signature" in obj:
            obj["signature"] = re.sub(
                r"\)(?= -> | where |$)", ") raises", obj["signature"], count=1
            )
        return obj

    (src / "compatible.json").write_text(
        json.dumps(json.loads(raw.read_text(), object_hook=compatible))
    )
    api = SITE / "src/content/docs/api"
    if api.exists():
        shutil.rmtree(api)
    report = src / "modo.log"
    with report.open("w") as stream:
        result = subprocess.run(
            ["modo", "build"], stdout=stream, stderr=subprocess.STDOUT
        )
    lines = report.read_text().splitlines()
    if result.returncode:
        print("\n".join(lines[-50:]))
        result.check_returncode()
    print("\n".join(line for line in lines if "coverage package" in line))
    print(
        sum("WARNING:" in line for line in lines), "Modo warnings. Full report:", report
    )
    run("node", "scripts/add-frontmatter.mjs", cwd=SITE)
    generate(api, json.loads(raw.read_text())["decl"], revision, options.baseline)
    check_readmes()
    public = SITE / "public"
    public.mkdir(exist_ok=True)
    shutil.copyfile("assets/blazeseq.svg", public / "favicon.svg")
    shutil.copyfile("tests/test_data/fastq_parser/example.fastq", public / "reads.fastq")
    for example in ("checked_readers.mojo", "gc_content.mojo"):
        shutil.copyfile(Path("examples") / example, public / example)
    run("npm", "ci", "--no-audit", "--no-fund", cwd=SITE)
    run("npm", "run", "dev" if options.serve else "build", cwd=SITE)
    if not options.serve:
        check_site(SITE / "dist", os.getenv("DOCS_BASE", "/BlazeSeq"))


if __name__ == "__main__":
    main()
