"""Extract concurrent stage counters from the pbsamoa scaling log."""

import csv
import re
import sys
from pathlib import Path

write = csv.writer(sys.stdout, lineterminator="\n").writerow
write(
    [
        "file",
        "workers_per_pool",
        "mode",
        "io_ms",
        "inflate_ms",
        "parse_ms",
        "full_queue_retries",
        "decode_ms",
        "batch_read_ms",
        "producer_retries",
    ]
)
for bench in Path(sys.argv[1]).read_text().split("=== pbsamoa benchmark: ")[1:]:
    name = bench.split()[0]
    workers = int(re.search(r"bgzf-threads=(\d+)", bench)[1])
    for mode, marker in (
        ("raw", "pipeline_raw_read("),
        ("full", f"record_reader(bgzf={workers},"),
    ):
        block = bench.split(marker)[1].split("---")[0]
        times = re.search(
            r"timing: io ([\d.]+)ms, decomp ([\d.]+)ms, parse ([\d.]+)ms", block
        ).groups()
        stalls = re.search(r"stalls: io=\d+, consumer=(\d+)", block)[1]
        decoded = ["", "", ""]
        if mode == "full":
            decoded = [
                *re.search(
                    r"timing: decode ([\d.]+)ms, batch_read ([\d.]+)ms", block
                ).groups(),
                re.search(r"stalls: producer=(\d+)", block)[1],
            ]
        write([name, workers, mode, *times, stalls, *decoded])
