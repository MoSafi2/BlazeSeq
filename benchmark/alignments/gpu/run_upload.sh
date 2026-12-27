#!/usr/bin/env bash
# Run from the repository root in the project Pixi environment.
set -euo pipefail
src=benchmark/alignments/gpu
out=${OUT:-.pixi/alignment-gpu/upload-run}
trials=${TRIALS:-5}
mkdir -p "$out"
mojo build -I . --Werror "$src/bam_upload.mojo" -o "$out/bam_upload"
"$out/bam_upload" "${DATA:-.pixi/alignment-suite/data}/synthetic.bam" "$trials" 32768 0 > "$out/synthetic.csv"
if [[ $# -ge 1 ]]; then
    "$out/bam_upload" "$1" "$trials" 32768 0 > "$out/hg.csv"
    for kib in 2048 8192 16384; do
        "$out/bam_upload" "$1" "$trials" "$kib" 16 > "$out/hg_$kib.csv"
    done
fi
python "$src/report_upload.py" "$out"
