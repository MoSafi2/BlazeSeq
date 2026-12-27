"""Generate repeatable uncompressed FASTQ inputs outside the timed region."""

import argparse
import math
import random
from pathlib import Path

DNA = b"ACGT" * 64


def generate(path: Path, target: int, long_reads: bool) -> None:
    lengths = random.Random(41)
    sequence = random.Random(42)
    bases = reads = 0
    with path.open("xb") as out:
        while bases < target:
            n = 150
            if long_reads:
                n = round(lengths.lognormvariate(math.log(15_000), 0.4))
                if not 5_000 <= n <= 40_000:
                    continue
            dna = sequence.randbytes(n).translate(DNA)
            out.write(b"@r%d\n%s\n+\n%s\n" % (reads, dna, b"I" * n))
            bases += n
            reads += 1
    print(path, reads, "reads", bases, "bases")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--full", action="store_true", help="300M bases per file")
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    for name in ("short", "long"):
        generate(
            args.directory / f"{name}.fastq",
            300_000_000 if args.full else 3_000_000,
            name == "long",
        )
