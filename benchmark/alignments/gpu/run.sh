#!/usr/bin/env bash
# Run from the repository root in the project Pixi environment.
set -euo pipefail
src=benchmark/alignments/gpu
out=${OUT:-.pixi/alignment-gpu/run}
data=${DATA:-.pixi/alignment-suite/data}
trials=${TRIALS:-5}
mkdir -p "$out"
for name in transfer stream pipeline; do
    mojo build -I . --Werror "$src/$name.mojo" -o "$out/$name"
done
"$out/transfer" > "$out/transfer.csv"
measure() {
    local name=$1
    shift
    "$out/pipeline" "$@" "$trials" > "$out/$name.csv"
}
measure synthetic "$data/synthetic.bam" 4 100000 16384
measure synthetic_sam "$data/synthetic.sam" 1 100000 16384
"$out/stream" "${1:-$data/synthetic.bam}" 4 "$trials" > "$out/stream.csv"
if [[ $# -ge 1 ]]; then
    measure hg "$1" 4 1000000 16384
    measure small "$1" 4 100000 1024
    measure large "$1" 4 100000 16384
    measure one "$1" 1 100000 16384
fi
if [[ $# -ge 2 ]]; then
    measure ont "$2" 4 10000 512
fi
if [[ $# -ge 3 ]]; then
    measure hg_sam "$3" 1 1000000 16384
fi
python "$src/report.py" "$out"
