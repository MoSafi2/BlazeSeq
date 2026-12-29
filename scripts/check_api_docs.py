"""Check Mojo API coverage and compile the examples users see in docstrings."""

import json
import re
import subprocess
import sys
import tempfile
import textwrap
from pathlib import Path


def declarations(node, path=""):
    """Keep overloads distinct. A re-export shares its definition's docs."""
    path = f"{path}.{node['name']}".lstrip(".")
    for group in ("packages", "modules", "structs", "traits"):
        for child in node.get(group, []):
            if child["kind"] in {"struct", "trait"}:
                yield f"{path}.{child['name']}", child
            yield from declarations(child, path)
    for group in ("fields", "aliases"):
        for item in node.get(group, []):
            yield f"{path}.{item['name']}", item
    for func in node.get("functions", []):
        for entry in func["overloads"]:
            yield f"{path}.{entry['signature']}", entry


# mojo doc hides underscored types, including cursors returned by public
# methods and traits that supply the SAM/BAM reader implementations.
BORROWED_API = re.compile(
    r"_(?:\w*(?:Views|Records|Rows|Batches|BatchIter)|Enumerate|Zip|Pairs|"
    r"ByteIter|CigarIter|ParsedScalars|Query|QuerySource|AlignmentReader|ReaderRow|EncodedRecord|IndexSource|"
    r"ColumnView|RowEnds|BamQuality|BamCigar|Scores|Ops|BamScalars|"
    r"HeaderFields|References|Blocks|DeviceOutput|DeviceSink|LineIteratorIter)"
)


def cursor_methods(path, source):
    owner = None
    # Preserve line numbers while ignoring declarations in examples.
    masked = re.sub(
        r'"""(.*?)"""', lambda m: "\n" * m[0].count("\n"), source, flags=re.S
    )
    lines = source.splitlines()
    for i, line in enumerate(masked.splitlines()):
        if re.match(r"^(struct|trait|def) ", line):
            match = re.match(r"(?:struct|trait) (\w+)", line)
            owner = match[1] if match and BORROWED_API.fullmatch(match[1]) else None
        match = re.match(r"    def ([A-Za-z]\w*|__\w+__)\b", line)
        if not owner or not match or match[1] in {"__init__", "__deinit__"}:
            continue
        end = i
        while end < len(lines) and not lines[end].split("#")[0].rstrip().endswith(":"):
            end += 1
        doc = next(
            (
                s.strip()
                for s in lines[end + 1 :]
                if s.strip() and not s.lstrip().startswith("#")
            ),
            "",
        )
        yield f"{path}:{i + 1} {owner}.{match[1]}", doc.startswith('"""')


def snippets(path, source):
    declaration = re.compile(
        r"^ *(?:def|struct|trait|enum|union|comptime|var) (\w+)", re.M
    )
    fence = re.compile(r"^[ \t]*```mojo[ \t]*\n(.*?)^[ \t]*```", re.M | re.S)
    previous = 0
    for doc in re.finditer(r'"""(.*?)"""', source, re.S):
        names = declaration.findall(source[previous : doc.start()])
        previous = doc.end()
        for block in fence.finditer(doc[1]):
            line = source.count("\n", 0, doc.start(1) + block.start(1)) + 1
            yield (
                path,
                line,
                names[-1] if names else "module",
                textwrap.dedent(block[1]),
            )


def compile_examples(examples, directory):
    # Compile fragments in separate scopes. Calling them from main forces
    # type checking and specialization, but we never execute the binary.
    lines = []
    locations = {}
    calls = []
    for i, (path, first, name, code) in enumerate(examples):
        lines.append(f"def snippet_{i}() raises:")
        for offset, line in enumerate(code.splitlines()):
            locations[len(lines) + 1] = f"{path}:{first+offset} ({name})"
            lines.append("    " + line)
        lines.append("")
        calls.append(f"    snippet_{i}()")
    program = directory / "examples.mojo"
    program.write_text("\n".join([*lines, "def main() raises:", *calls, ""]))
    result = subprocess.run(
        [
            "mojo",
            "build",
            "--Werror",
            "-I",
            ".",
            "--target-accelerator=nvidia:sm_89",
            str(program),
            "-o",
            str(directory / "examples"),
        ],
        text=True,
        stderr=subprocess.PIPE,
    )
    # Point diagnostics back at the original file, even after temp cleanup.
    for line in result.stderr.splitlines():
        match = re.search(r"examples\.mojo:(\d+):", line)
        if match and (location := locations.get(int(match[1]))):
            print(f"Inline example in {location}", file=sys.stderr)
        print(line, file=sys.stderr)
    if result.returncode:
        raise SystemExit(1)


def main():
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        api = directory / "api.json"
        subprocess.run(["mojo", "doc", "-o", str(api), "blazeseq"], check=True)
        checks = [
            (name, bool(item.get("summary", "").strip()))
            for name, item in declarations(json.loads(api.read_text())["decl"])
        ]
        examples = []
        for path in sorted(Path("blazeseq").rglob("*.mojo")):
            source = path.read_text()
            checks.extend(cursor_methods(path, source))
            examples.extend(snippets(path, source))
        if not checks or not examples:
            raise SystemExit("Empty API inventory or no inline examples found")
        missing = [name for name, documented in checks if not documented]
        print(
            f"Documented {len(checks)-len(missing)}/{len(checks)} declarations, "
            f"checking {len(examples)} examples",
            flush=True,
        )
        for name in missing:
            print(f"Missing documentation in {name}", file=sys.stderr)
        compile_examples(examples, directory)
        if missing:
            raise SystemExit(1)


if __name__ == "__main__":
    main()
