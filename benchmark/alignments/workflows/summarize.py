"""Check the workflow trial matrix and print median measurements as Markdown."""

import argparse
import csv
from collections import defaultdict
from statistics import median

from run import CASES, READERS


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv")
    parser.add_argument(
        "--metric",
        choices=["seconds", "cpu_seconds", "peak_mib", "speedup", "spread", "busy"],
        default="seconds",
        help="speedup uses BlazeSeq views at the same core count, spread is (max-min)/median in percent",
    )
    args = parser.parse_args()
    samples = defaultdict(dict)
    baseline = ("old-scalar", "old-batch")
    outputs = {}
    with open(args.csv, newline="") as src:
        for row in csv.DictReader(src):
            case = row["file"], row["workflow"]
            signature = row["output_rows"], row["sha256"]
            if case not in CASES or outputs.setdefault(case, signature) != signature:
                raise ValueError(f"Unknown case or inconsistent outputs for {case}")
            reader = row["reader"]
            key = case, int(row["cores"]), reader
            trial = int(row["trial"])
            if reader not in READERS + baseline or trial in samples[key]:
                raise ValueError(f"Unknown reader or duplicate trial for {key}")
            if args.metric == "peak_mib":
                value = float(row["peak_kib"]) / 1024
            elif args.metric == "busy":
                value = float(row["cpu_seconds"]) / float(row["seconds"])
            elif args.metric == "cpu_seconds":
                value = float(row["cpu_seconds"])
            else:
                value = float(row["seconds"])
            samples[key][trial] = value

    cores = sorted({n for _, n, _ in samples})
    trials = max(t for values in samples.values() for t in values)
    readers = READERS
    headings = ["BlazeSeq views", "BlazeSeq batches", "HTSlib", "noodles"]
    if any(reader in baseline for _, _, reader in samples):
        readers = baseline + READERS
        headings = ["Previous views", "Previous batches"] + headings
    print("| BAM | Workflow | Cores | " + " | ".join(headings) + " |")
    print("|---|---|" + "---:|" * (len(readers) + 1))
    for n in cores:
        for case in CASES:
            cells = []
            for reader in readers:
                data = samples[case, n, reader]
                if set(data) != set(range(1, trials + 1)):
                    raise ValueError(f"Missing trials for {case}, {n}, {reader}")
                values = data.values()
                mid = median(values)
                if args.metric == "speedup":
                    mid = median(samples[case, n, "scalar"].values()) / mid
                elif args.metric == "spread":
                    mid = 100 * (max(values) - min(values)) / mid
                cells.append(f"{mid:.3f}")
            print("| " + " | ".join([*case, str(n), *cells]) + " |")


if __name__ == "__main__":
    main()
