"""Generate reproducible SAM, BGZF SAM and BAM inputs outside the source tree."""

import argparse
import random
import subprocess
from common import DATA, TOOLS, digest, output, save

SAMTOOLS = TOOLS / "samtools" if (TOOLS / "samtools").is_file() else "samtools"
TAGS = (
    "AC:A:!\tHX:H:A0BC\tUI:i:4294967295\tFA:f:-1.25\tZZ:Z:a b"
    "\tXc:B:c,-128,127\tXC:B:C,0,255\tXs:B:s,-32768,32767\tXS:B:S,0,65535"
    "\tXi:B:i,-2147483648,2147483647\tXI:B:I,0,4294967295\tXf:B:f,-1.25,2.5"
)
HEADER = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:ref\tLN:500000000\n"


def generate(path, count, seed, length, rich):
    rng = random.Random(seed)
    with path.open("w") as out:
        out.write(HEADER)
        for i in range(count):
            flag = rng.choice([0, 16, 256, 2048, 0, 0])
            mq = rng.choice([0, 29, 30, 60, 255])
            seq = "".join(rng.choices("ACGT", k=length))
            tags = TAGS if rich else f"NM:i:{i%7}\tRG:Z:group{i%4}"
            out.write(
                f"q{i}\t{flag}\tref\t{i+1}\t{mq}\t{length}M\t*\t0\t0\t{seq}\t{'I'*length}\t{tags}\n"
            )


def convert(path):
    for fmt, suffix in (("bam", ".bam"), ("sam,level=5", ".sam.bgz")):
        dest = path.with_suffix(suffix)
        subprocess.run(
            [SAMTOOLS, "view", "-h", "--no-PG", "-O", fmt, "-o", dest, path],
            check=True,
        )
        with dest.open("rb") as stream:
            if stream.read(2) != b"\x1f\x8b":
                raise ValueError(f"Uncompressed output {dest}")
        subprocess.run([SAMTOOLS, "index", "-c", dest], check=True)
        if suffix == ".bam":
            subprocess.run([SAMTOOLS, "index", "-b", dest], check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--records", type=int, default=100000)
    parser.add_argument("--length", type=int, default=150)
    parser.add_argument("--seed", type=int, default=67)
    parser.add_argument("--rich", action="store_true")
    args = parser.parse_args()
    if args.records < 1 or args.length < 1:
        parser.error("length and records must be positive")
    DATA.mkdir(parents=True, exist_ok=True)
    path = DATA / "synthetic.sam"
    generate(path, args.records, args.seed, args.length, args.rich)
    convert(path)
    save(
        DATA / "manifest.json",
        dict(
            parameters=vars(args),
            samtools=output(SAMTOOLS, "--version-only"),
            files={p.name: digest(p) for p in sorted(DATA.glob("synthetic.*"))},
        ),
    )


if __name__ == "__main__":
    main()
