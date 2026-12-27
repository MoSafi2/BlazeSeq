#!/usr/bin/env bash
# Run from the repository root in the project Pixi environment.
set -euo pipefail
src=benchmark/alignments/gpu
out=${OUT:-.pixi/alignment-gpu/field-run}
trials=${TRIALS:-5}
mkdir -p "$out"
mojo build -I . -I "$src" --Werror "$src/bam_fields.mojo" -o "$out/bam_fields"
for stem in reads long indexed edges; do
    "$out/bam_fields" "tests/test_data/alignment/$stem.bam" 1 16 >/dev/null
done
"$out/bam_fields" "${DATA:-.pixi/alignment-suite/data}/synthetic.bam" "$trials" 0 > "$out/synthetic.csv"
if [[ $# -ge 1 ]]; then
    "$out/bam_fields" "$1" "$trials" 0 > "$out/hg.csv"
fi
python "$src/report_fields.py" "$out"
