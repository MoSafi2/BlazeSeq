"""Exercise handbook programs with the same input and output as the guides."""

import gzip
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
SAMPLE = ROOT / "tests/test_data/fastq_parser/example.fastq"
EXPECTED = """EAS54_6_R1_2_1_413_324 25
EAS54_6_R1_2_1_540_792 25
EAS54_6_R1_2_1_443_348 25
"""


def check(name, *args, expected=None, fails=False):
    file = ROOT / "examples" / name
    cmd = (
        [sys.executable]
        if name.endswith(".py")
        else ["pixi", "run", "mojo", "run", "-I", ".", str(file)]
    )
    if name.endswith(".py"):
        cmd.append(str(file))
    result = subprocess.run([*cmd, *args], text=True, capture_output=True, timeout=180)
    if bool(result.returncode) != fails or (
        expected is not None and result.stdout != expected
    ):
        raise RuntimeError(f"{name}: {result.stdout!r} {result.stderr}")
    print("Passed", name)


def main():
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)
        bad = path / "bad.fastq"
        bad.write_text("@broken\nACGT\n+\n!\n")
        if "--python" in sys.argv:
            check("read_fastq.py", SAMPLE, expected=EXPECTED)
            check("read_fastq.py", bad, fails=True)
            check("batches.py", SAMPLE, expected="3\n")
            import blazeseq

            for name in blazeseq.__all__:
                getattr(blazeseq, name)
            return
        if "--gpu" in sys.argv:
            check("gc_content.mojo", SAMPLE, expected="52.0\n60.0\n72.0\n")
            mixed = path / "mixed.fastq"
            mixed.write_text("@a\ngCNn\n+\nIIII\n@b\nA\n+\nI\n@c\nGc\n+\nII\n")
            check("gc_content.mojo", mixed, expected="50.0\n0.0\n100.0\n")
            return
        stats = "fastq_stats.mojo"
        check(stats, SAMPLE, expected="Reads: 3\nBases: 75\nMean length (bp): 25.0\n")
        check(
            stats,
            SAMPLE.with_name("empty.fastq"),
            expected="Reads: 0\nBases: 0\nMean length (bp): undefined\n",
        )
        mixed = path / "mixed.fastq"
        mixed.write_text("@a\nAC\n+\nII\n@b\nGTA\n+\nIII\n")
        check(stats, mixed, expected="Reads: 2\nBases: 5\nMean length (bp): 2.5\n")
        mixed.write_bytes(mixed.read_bytes() + b"@broken\nACGT\n+\n!!")
        check(stats, mixed, fails=True, expected="")
        check(
            "keep_read.mojo",
            SAMPLE,
            expected="EAS54_6_R1_2_1_413_324 EAS54_6_R1_2_1_540_792\n",
        )
        check("batch_sizes.mojo", SAMPLE, expected="2 50\n1 25\n")
        check("checked_fastq.mojo", SAMPLE, expected=EXPECTED)
        check("checked_fastq.mojo", bad, fails=True)
        check(
            "checked_readers.mojo",
            expected="r1 4\nchr1 1 8 6\nchr1 4\ng1\ng1\nchr1\n4\n",
        )
        check("inspect.mojo", SAMPLE, expected=EXPECTED)
        check("validate_fastq.mojo", SAMPLE, expected=EXPECTED)
        bed = path / "input.bed"
        bed.write_text("chr1\t0\t8\tgene\t30\t+\n")
        check("validate_bed.mojo", bed, expected="chr1 8\n")
        fasta = path / "genome.fa"
        fasta.write_text(">chr1\nAC\nGT\n>skip\nNN\n")
        check("chunks.mojo", fasta, expected="chr1\n4\n")
        check("memory_writer.mojo", expected="16\n")
        check("batches.mojo", SAMPLE, expected="3\n")
        check(
            "paired.mojo",
            SAMPLE,
            SAMPLE,
            expected="".join(
                f"{row.split()[0]} {row.split()[0]}\n" for row in EXPECTED.splitlines()
            ),
        )
        for name in ["filter_fastq.mojo", "example_fastq_writer.mojo"]:
            out = path / (name + ".gz")
            check(name, SAMPLE, out)
            if gzip.decompress(out.read_bytes()) != SAMPLE.read_bytes():
                raise RuntimeError(f"Incorrect output from {name}")


if __name__ == "__main__":
    main()
