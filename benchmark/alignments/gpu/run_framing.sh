#!/usr/bin/env bash
# Run in the Pixi environment. Optional argument is a second, larger BAM.
set -euo pipefail
src=benchmark/alignments/gpu
out=${OUT:-.pixi/alignment-gpu/framing-run}
trials=${TRIALS:-9}
mkdir -p "$out"
exe="$out/framing"
mojo build -I . --Werror "$src/bam_framing.mojo" -o "$exe"
python -B "$src/test_framing.py" "$exe"
for f in reads edges long indexed; do
    "$exe" "tests/test_data/alignment/$f.bam" 0 32768 1 >/dev/null
done
"$exe" "${DATA:-.pixi/alignment-suite/data}/synthetic.bam" "$trials" 32768 > "$out/synthetic.csv"
if [[ $# -ge 1 ]]; then
    "$exe" "$1" "$trials" 32768 > "$out/hg.csv"
    # Reuse actual sweep points, including the final affinity-limited count.
    for workers in $(awk -F, 'NR > 1 {last=$1; if ($1==8) eight=1} END {if(eight && last!=8) print 8; print last}' "$out/hg.csv"); do
        for kib in 4096 8192 16384 65536; do
            "$exe" "$1" "$trials" "$kib" "$workers" > "$out/hg-$workers-$kib.csv"
        done
    done
fi
python "$src/report_framing.py" "$out"
