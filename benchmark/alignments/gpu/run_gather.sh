#!/usr/bin/env bash
# From the project root in the project Pixi environment.
set -euo pipefail
src=benchmark/alignments/gpu
out=${OUT:-.pixi/alignment-gpu/gather-run}
trials=${TRIALS:-5}
mkdir -p "$out"
mojo build -I . --Werror "$src/bam_gather.mojo" -o "$out/bam_gather"
"$out/bam_gather" "${DATA:-.pixi/alignment-suite/data}/synthetic.bam" "$trials" > "$out/synthetic.csv"
if [[ $# -ge 1 ]]; then
    "$out/bam_gather" "$1" "$trials" > "$out/hg.csv"
fi
python "$src/report_gather.py" "$out"
