"""Generate independent output tables. Run with pysam and samtools 1.25."""

import argparse
import collections
import itertools
import subprocess
from pathlib import Path

import pysam


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("samtools")
    parser.add_argument("file", choices=["atac", "rna", "ont"])
    args = parser.parse_args()
    bam = args.data / (args.file + ".bam")

    def sam(command, *opts):
        return subprocess.check_output(
            [args.samtools, command, "-@", "4", *opts, bam], text=True
        )

    def save(name, lines):
        with (args.data / f"{name}.ref").open("w") as out:
            for row in lines:
                print(*row, file=out)

    flags = [
        tuple(map(int, line.split("\t")[:2]))
        for line in sam("flagstat", "-O", "tsv").splitlines()
        if not line.endswith("%")
    ]
    assert len(flags) == 16
    print(args.file, sum(flags[0]), flush=True)
    save(args.file + "-flags", ((i, *pair) for i, pair in enumerate(flags)))
    if args.file == "ont":
        save("hp1", [(int(sam("view", "-c", "-d", "HP:1")),)])
    with pysam.AlignmentFile(bam, "rb", threads=4) as src:
        reads = src.fetch(until_eof=True)
        if args.file == "rna":

            def introns():
                for tid, group in itertools.groupby(
                    reads, key=lambda r: r.reference_id
                ):
                    if tid < 0:
                        continue
                    table = src.find_introns(r for r in group if not r.flag & 0x904)
                    for (start, end), n in table.items():
                        yield tid, start, end, n

            save("junctions", introns())
        elif args.file == "atac":
            hist = collections.Counter()
            for r in reads:
                if (
                    r.flag & 0x43 == 0x43
                    and not r.flag & 0xF0C
                    and 30 <= r.mapping_quality < 255
                    and r.template_length
                ):
                    hist[min(abs(r.template_length), 2001)] += 1
            save("fragments", sorted(hist.items()))
        else:
            counts = collections.Counter()
            bases = collections.Counter()
            for r in reads:
                if r.flag & 0xF04 or not 20 <= r.mapping_quality < 255:
                    continue
                hp = r.get_tag("HP") if r.has_tag("HP") else 0
                k = hp if hp in (0, 1, 2) else 3
                counts[k] += 1
                bases[k] += r.query_length
            save("yield", ((k, counts[k], bases[k]) for k in range(4)))
    if args.file == "rna":
        with pysam.AlignmentFile(bam, "rb", threads=4) as src:
            hist = collections.Counter(
                256 if r.is_unmapped else r.mapping_quality
                for r in src.fetch(until_eof=True)
                if not r.flag & 0x900
            )
            save("mapq", sorted(hist.items()))


if __name__ == "__main__":
    main()
