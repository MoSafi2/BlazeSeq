"""Enrich Modo pages with Mojo API details."""

import ast
from collections import defaultdict
import json
from pathlib import Path
import re

REPO = "https://github.com/MoSafi2/BlazeSeq/blob/"
BASELINE = Path("docs/coverage.json")
SPECIAL = {
    "Writer": (
        "writers",
        "Standard Mojo formatting trait. Use WriterBackend for checked output.",
    ),
    "LineIteratorError": (
        "buffered",
        "Line status for EOF, incomplete input, insufficient space or a backend failure.",
    ),
}


def missing(decl):
    """Match overloads by signature so another overload cannot conceal a gap."""
    gaps = defaultdict(list)

    def visit(obj, parent):
        name = obj["name"]
        if name.startswith("_") and not name.startswith("__"):
            return
        path = parent + "." + name if parent else name
        for item in obj.get("overloads", [obj]):
            if not (item.get("summary") or item.get("description")):
                gaps[parent].append(item.get("signature", name))
        for key in (
            "packages",
            "modules",
            "traits",
            "structs",
            "functions",
            "aliases",
            "fields",
        ):
            for child in obj.get(key, []):
                visit(child, path)

    visit(decl, "")
    return gaps


def verify_coverage(gaps, update):
    current = {key: sorted(set(items)) for key, items in gaps.items() if items}
    if update:
        BASELINE.write_text(json.dumps(current, sort_keys=True, indent=2) + "\n")
    previous = json.loads(BASELINE.read_text())
    for label, left, right in [
        ("Undocumented public API", current, previous),
        ("Remove resolved gaps from baseline", previous, current),
    ]:
        diff = [
            f"{key}: {value}"
            for key in left
            for value in left[key]
            if value not in right.get(key, [])
        ]
        if diff:
            raise ValueError(label + "\n" + "\n".join(diff))
    print(sum(map(len, current.values())), "existing documentation gaps")


def category(name):
    if (
        name.startswith(("Device", "Staged", "Packed"))
        or name in {"Seq", "Full", "Qual", "Both", "Encoding", "move_staged_to_device"}
        or "_batch_to_" in name
        or name.startswith("download_")
    ):
        return "GPU and packing", "device-batches"
    if name in {
        "open_writer",
        "BedWriter",
        "WriterHandle",
        "BufferedWriter",
        "FileWriter",
        "WriterBackend",
        "Compression",
        "GzipEncoder",
        "Writer",
    }:
        return "Write records", "writing"
    for prefix in ("Fastq", "Fasta", "Fai", "Bed", "Gff3", "Gtf", "Delimited"):
        if name.removeprefix("Paired").startswith(prefix):
            return (
                "Read files" if name.endswith("Reader") else "Records and fields",
                "formats/" + prefix.lower(),
            )
    return "Supporting types and I/O", "reading"


def usage(name, guide):
    if name in ("PairedFastqReader", "PairError"):
        return (
            "Check mate counts by reading to exhaustion. IDs need a separate comparison.",
            "paired.mojo",
        )
    if name == "FastqBatch":
        return (
            "Own a group of reads. Reuse its buffers with read_into. A later error can leave a valid prefix.",
            "batches.mojo",
        )
    if guide == "device-batches":
        return (
            "Keep the device context alive. Respect stream order and synchronize before reading copied host data. Select only required columns to limit transfers.",
            "device_batches.mojo",
        )
    if name == "BedWriter":
        return (
            "Use write_record for an owned BED feature. Prefer open_writer for checked file completion.",
            None,
        )
    if guide == "writing" and name in ("open_writer", "WriterHandle", "BufferedWriter"):
        return (
            "Complete the output scope before reporting success. Failures can leave a partial file.",
            "example_fastq_writer.mojo",
        )
    if guide.startswith("formats/"):
        example = (
            "checked_fastq.mojo" if guide.endswith("fastq") else "checked_readers.mojo"
        )
        if example == "checked_readers.mojo":
            section = {"fai": "index", "delimited": "table", "gff3": "gff"}.get(
                guide.split("/")[-1], guide.split("/")[-1]
            )
            example += "#" + section
        if name.endswith("Reader"):
            return (
                "Use `next_view()` before advancing or `next_record()` to keep data. Both return None at EOF and raise on input failure. Iterator fetch errors print a diagnostic and stop.",
                example,
            )
        if name.endswith("View"):
            return (
                "Use borrowed fields before advancing the reader. Retain an owned record for later processing.",
                example,
            )
        if name.endswith("Record"):
            return (
                "Keep the owned result of `next_record()` across reads. For repeated scans reuse storage with `read_into(record)`.",
                example,
            )
    return "", None


def mojo_pages(api, revision):
    root = api / "blazeseq"
    for name, (module, summary) in SPECIAL.items():
        page = root / "io" / module / (name + ".md")
        if not page.exists():
            page.write_text(
                f"---\ntitle: {name}\n---\n\n{summary}\n\n[Module source]({REPO}{revision}/blazeseq/io/{module}.mojo)\n"
            )
    by_name = defaultdict(list)
    for page in root.rglob("*.md"):
        text = page.read_text().replace(REPO + "main/", REPO + revision + "/")
        text = text.replace("[🡭]", "[View source]")
        text = re.sub(
            r"\*\*Raises:\*\*[ \t]*\n(?:[ \t]*\n)*(?=```|##|\Z)", "", text, flags=re.M
        )
        page.write_text(text)
        if page.stem != "index":
            by_name[page.stem].append(page)

    module = ast.parse(Path("blazeseq/__init__.mojo").read_text())
    exports = sorted(
        alias.name
        for node in module.body
        if isinstance(node, ast.ImportFrom)
        for alias in node.names
    )
    groups = defaultdict(list)
    for name in exports:
        if len(by_name[name]) != 1:
            raise ValueError(f"Expected one public route for {name}: {by_name[name]}")
        page = by_name[name][0]
        group, guide = category(name)
        route = page.relative_to(api).with_suffix("").as_posix().lower()
        groups[group].append(f"[`{name}`](./{route}/)")
        depth = "../" * (len(page.relative_to(api).parts) + 1)
        front, body = page.read_text().split("---\n", 2)[1:]
        intro, file = usage(name, guide)
        links = f"[Guide]({depth}{guide}/) · [Defining module](../) · [API index]({depth}api/)"
        content = f"---\n{front}---\n\n`from blazeseq import {name}`\n\n{links}\n\n{intro}\n\n{body}"
        if file:
            content += "\n## Workflow example\n\n"
            if "#" in file:
                content += "Excerpt from `examples/checked_readers.mojo`. Run the full program with `pixi run mojo run -I . examples/checked_readers.mojo`.\n\n"
            content += f"```example\n{file}\n```\n"
        page.write_text(content)
    index = [
        "---\ntitle: Mojo API reference\n---",
        "Import these names directly from `blazeseq`. Each entry links to its defining module.",
        "[Package details](./blazeseq/)",
    ]
    for group in (
        "Read files",
        "Records and fields",
        "Write records",
        "GPU and packing",
        "Supporting types and I/O",
    ):
        index.extend(["## " + group, " · ".join(groups[group])])
    (api / "index.md").write_text("\n\n".join(index) + "\n")
    print(len(exports), "Mojo re-exports")


def generate(api, decl, revision, update):
    gaps = missing(decl)
    mojo_pages(api, revision)
    verify_coverage(gaps, update)
