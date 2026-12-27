#!/usr/bin/env bash
# Run in the project environment. Paired files are compared after every trial.
set -euo pipefail
src=benchmark/alignments/gpu
mode=${MODE:-rewrite}
case "$mode" in
    rewrite|staging) ;;
    *) echo "Use MODE=rewrite or MODE=staging" >&2; exit 1 ;;
esac
out=${OUT:-.pixi/alignment-gpu/$mode}
trials=${TRIALS:-5}
mkdir -p "$out"
mojo build -I . --Werror "$src/bam_rewrite.mojo" -o "$out/run"
"$out/run" "${DATA:-.pixi/alignment-suite/data}/synthetic.bam" "$out/synthetic" "$trials" 0 "$mode" > "$out/synthetic.csv"
python "$src/verify_rewrite.py" "${DATA:-.pixi/alignment-suite/data}/synthetic.bam" "$out/synthetic"
if [[ $# -ge 1 ]]; then
    "$out/run" "$1" "$out/hg" "$trials" 0 "$mode" > "$out/hg.csv"
    python "$src/verify_rewrite.py" "$1" "$out/hg"
fi
python "$src/report_rewrite.py" "$out"
