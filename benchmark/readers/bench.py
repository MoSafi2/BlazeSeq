"""Measure checked Mojo reader paths with deterministic fixtures (from repo root)."""

import argparse
import gzip
import hashlib
from pathlib import Path
import statistics
import subprocess
import tempfile

WORK = {
    # records, row template, expected end or length
    "short": (200000, ">r{}\n" + "ACGT" * 38 + "\n", 152),
    "long": (512, ">r{}\n" + ("ACGT" * 20 + "\n") * 1024, 81920),
    "bed3": (1000000, "c{}\t0\t100\n", 100),
    "bed12": (400000, "c{}\t0\t100\tn\t100\t+\t0\t100\t0\t2\t20,30,\t0,70,\n", 100),
    "fai": (600000, "c{}\t100\t1234\t80\t81\n", 100),
    "gff": (
        350000,
        "chr1\ts\tgene\t1\t100\t.\t+\t.\tID=g{};Name=example;Dbxref=A:1,B:2\n",
        100,
    ),
    "gtf": (
        350000,
        'chr1\ts\texon\t1\t100\t.\t+\t.\tgene_id "g{}"; transcript_id "t1"; exon_number 1;\n',
        100,
    ),
    "agat": (350, "", 0),
    "bed6plus": (350000, "c{}\t0\t100\tn\t100\t+\ta\tb\tc\td\n", 100),
    "tsv": (500000, "c{}\tA\tB\n", 3),
    "wide": (50000, "c{}" + "\tx" * 99 + "\n", 100),
    "line": (32, "c{}\t" + "x" * 1048576 + "\n", 2),
}
TYPES = dict(
    agat="Gff3",
    bed6plus="Bed",
    short="Fasta",
    long="Fasta",
    bed3="Bed",
    bed12="Bed",
    fai="Fai",
    gff="Gff3",
    gtf="Gtf",
    tsv="Delimited",
    wide="Delimited",
    line="Delimited",
)


# Validate representative values independently of the timed aggregate.
CHECKS = {
    "short": 'len(sample)==152 and String(sample.id())=="r0"',
    "long": 'len(sample)==81920 and String(sample.id())=="r0"',
    "bed3": 'sample.chrom()=="c0" and sample.chrom_start()==0',
    "bed12": "sample.BlockSizes.value()[1]==30 and sample.BlockStarts.value()[1]==70",
    "bed6plus": 'sample.OtherFields.value()[3].to_string()=="d"',
    "fai": "sample.offset()==1234 and sample.line_width()==81",
    "gff": 'sample.get_all_attributes("Dbxref")[1].to_string()=="B:2"',
    "gtf": 'sample.get_attribute("transcript_id").value().to_string()=="t1"',
    "agat": 'sample.get_attribute("ID").value().to_string()=="ENST00000545217.1"',
    "tsv": 'sample[2].to_string()=="B"',
    "wide": 'sample[99].to_string()=="x"',
    "line": "len(sample.get_span(1))==1048576",
}


def runner(name, mode, old, compressed, verify_fields=False):
    typ = TYPES[name]
    if old:
        # The baseline checkout predates the path constructors.
        source = "GzipReader[FileReader]" if compressed else "FileReader"
        src = "GzipReader(FileReader(Path(path)))" if compressed else "FileReader(Path(path))"
        reader = f"{typ}Reader[{source}]({src})"
        imports = "from std.pathlib import Path\nfrom blazeseq import FileReader\nfrom blazeseq.io import GzipReader"
    else:
        fields = f"[{name[3:].removesuffix('plus')}]" if typ == "Bed" else ""
        reader = f"{typ}Reader{fields}(path)"
        imports = ""
    owned = mode in ("records", "reuse", "fields", "retain")
    value = {
        "Bed": "Int(row.ChromEnd)" if old and owned else "Int(row.chrom_end())",
        "Fasta": "len(row)",
        "Fai": "Int(row.length())",
        "Delimited": "len(row)",
    }.get(typ, "Int(row.End)" if old and owned else "Int(row.end())")
    if old:
        value = value.replace("row.chrom_end()", "row.chrom_end").replace(
            "row.end()", "row.end"
        )
    loop = "while case .some(row) = reader.next_view():"
    if mode == "collect":
        loop = "var rows = reader.collect()\n        for row in rows:"
    elif mode in ("records", "fields", "retain"):
        loop = (
            "for row in reader.records():"
            if old
            else "while case .some(row) = reader.next_record():"
        )
    elif mode == "reuse":
        loop = f"var row = {typ}Record()\n        while reader.read_into(row):"
    elif old:
        loop = (
            "while case .some(row) = reader.read_view():"
            if typ in ("Gtf", "Gff3", "Delimited")
            else "for row in reader.views():"
        )
    if mode in ("fields", "retain"):
        value = "Int(row.get_span(0)[1]) + Int(row.get_span(2)[0])"
    if mode == "retain":
        loop = "for row in reader.records():"
        loop = "var kept = List[DelimitedRecord[64]](capacity=500000)\n        " + loop
        loop += "\n            kept.append(row^)\n        for row in kept:"
    check = "row.validate()" if mode == "validate" else ""
    if mode == "lookup":
        key = "ID" if typ == "Gff3" else "gene_id"
        check = f'if not row.attributes().get("{key}"):\n                raise Error("missing ID")'
    verify = (
        ""
        if old or not verify_fields
        else f"""
    var probe = {reader}
    var first = probe.next_record()
    if not first:
        raise Error("Missing first row")
    var sample = first.take()
    if not ({CHECKS[name]}):
        raise Error("Incorrect first row")
    """
    )
    return f"""from std.sys import argv
from std.time import perf_counter_ns
from blazeseq import {typ}Reader, {typ}Record
{imports}

def main() raises:
    var path = String(argv()[1]){verify}
    for _ in range(8):
        var count = 0
        var digest = 0
        var start = perf_counter_ns()
        var reader = {reader}
        {loop}
            {check}
            count += 1
            digest += {value}
        print(count, digest, perf_counter_ns()-start)
    var status = open("/proc/self/status", "r")
    for line in status.read().split("\\n"):
        if line.startswith("VmHWM"):
            print(line)
    status^.close()
"""


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--baseline", type=Path, help="directory containing f2b433a7 blazeseq sources"
    )
    parser.add_argument("--only", nargs="+", choices=WORK, default=list(WORK))
    parser.add_argument(
        "--modes",
        nargs="+",
        choices=[
            "views",
            "validate",
            "records",
            "reuse",
            "lookup",
            "collect",
            "fields",
            "retain",
        ],
        default=["views", "validate", "records", "reuse", "lookup"],
    )
    parser.add_argument("--plain", action="store_true")
    parser.add_argument(
        "--verify-fields",
        action="store_true",
        help="Check first owned row before timing. Run separately because this changes compiled code.",
    )
    parser.add_argument(
        "--repro",
        action="store_true",
        help="run the combined annotation loop regression",
    )
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "rows"
        script = Path(tmp) / "scan.mojo"
        for name in args.only:
            n, row, expected = WORK[name]
            if name == "agat":
                data = (
                    Path("tests/test_data/agat/gff_syntax/in/36_test.gff")
                    .read_bytes()
                    .rstrip(b"\n")
                    + b"\n"
                )
                ends = [
                    int(line.split(b"\t")[4])
                    for line in data.splitlines()
                    if line and not line.startswith(b"#")
                ]
                path.write_bytes(data * n)
                digest = n * sum(ends)
                n *= len(ends)
            else:
                with path.open("w") as out:
                    for i in range(n):
                        out.write(row.format(i))
                digest = n * expected
            size = path.stat().st_size
            print(
                "#",
                name,
                size,
                hashlib.sha256(path.read_bytes()).hexdigest(),
                flush=True,
            )
            if args.repro:
                if name in ("gff", "gtf"):
                    for flags in ([], ["-D", "ASSERT=all"]):
                        out = subprocess.check_output(
                            [
                                "pixi",
                                "run",
                                "mojo",
                                "run",
                                "--Werror",
                                "-I",
                                ".",
                                *flags,
                                Path(__file__).with_name("combined.mojo"),
                                name + "-views",
                                path,
                                "3",
                            ],
                            text=True,
                        )
                        print(out, flush=True)
                        assert len(out.splitlines()) == 3 and all(
                            list(map(int, r.split()[2:4])) == [n, digest]
                            for r in out.splitlines()
                        )
                continue
            for compressed in [False] if args.plain else [False, True]:
                if compressed:
                    path.write_bytes(
                        gzip.compress(path.read_bytes(), compresslevel=6, mtime=0)
                    )
                for mode in args.modes:
                    if mode in ("fields", "retain") and name != "tsv":
                        continue
                    if mode == "collect" and name != "fai":
                        continue
                    if mode == "lookup" and name not in ("gff", "gtf"):
                        continue
                    for base in [args.baseline, None] if args.baseline else [None]:
                        if base and (
                            mode
                            not in ("views", "records", "collect", "fields", "retain")
                            or name in ("wide", "line", "bed6plus")
                            or (mode == "views" and TYPES[name] == "Fasta")
                        ):
                            continue
                        script.write_text(
                            runner(
                                name, mode, bool(base), compressed, args.verify_fields
                            )
                        )
                        result = subprocess.check_output(
                            [
                                "pixi",
                                "run",
                                "mojo",
                                "run",
                                "--Werror",
                                "-I",
                                base or ".",
                                script,
                                path,
                            ],
                            text=True,
                        )
                        rows = result.splitlines()
                        peak = (
                            int(rows.pop().split()[1])
                            if rows[-1].startswith("VmHWM")
                            else None
                        )
                        samples = [list(map(int, r.split())) for r in rows]
                        expected_sum = (
                            sum(ord(str(i)[0]) + ord("B") for i in range(n))
                            if mode in ("fields", "retain")
                            else digest
                        )
                        assert len(samples) == 8 and all(
                            r[:2] == [n, expected_sum] for r in samples
                        ), result
                        ms = [round(r[2] / 1e6, 3) for r in samples[1:]]
                        median = statistics.median(ms)
                        print(
                            name,
                            "gzip" if compressed else "plain",
                            mode,
                            "base" if base else "new",
                            round(size / median / 1000, 1),
                            round(n * 1000 / median),
                            peak,
                            *ms,
                            flush=True,
                        )


if __name__ == "__main__":
    main()
