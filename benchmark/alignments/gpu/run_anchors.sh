#!/usr/bin/env bash
# Run in the project Pixi environment. Use a fresh directory for private BAMs.
set -euo pipefail
if [[ $# != 4 ]]; then
    echo "usage: $0 atac-10m.bam rna-10m.bam hifi.bam ontdna.bam" >&2
    exit 1
fi
src=benchmark/alignments/gpu
out=${OUT:-.pixi/alignment-gpu/anchor-run}
workers=${WORKERS:-8}
trials=${TRIALS:-8}
mkdir -p "$out"
exe="$out/compare"
mojo build -I . --Werror "$src/bam_anchors.mojo" -o "$exe"
python -B "$src/test_anchors.py" "$exe"
measure() {
    python -B "$src/block_alignment.py" "$2" > "$out/$1.profile"
    "$exe" "$2" "$trials" 32768 "$workers" > "$out/$1.csv"
    "$exe" "$2" -1 32768 "$workers" > "$out/$1.resident"
}
measure atac "$1"
measure rna "$2"
measure hifi "$3"
measure ontdna "$4"
scratch=$(mktemp -d "$out/inputs.XXXXXXXX")
python -B "$src/reblock.py" "$1" 2000000 "$scratch/atac"
python -B "$src/reblock.py" "$3" 26297 "$scratch/hifi"
for sample in atac hifi; do
    for policy in packed fixed random; do
        measure "$sample-$policy" "$scratch/$sample/$policy.bam"
    done
done
python "$src/report_anchors.py" "$out"
